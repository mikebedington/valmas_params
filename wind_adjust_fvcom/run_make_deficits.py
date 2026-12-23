#!/usr/bin/env python
"""
Compute PyWake wind-speed deficits directly on the FVCOM model grid's elements
for a matrix of wind speeds and directions (see config.yaml for the settings
and README.md for the output format).

Each wind speed is written to its own partial file, deficit(point, dir), in
paths.partial_dir; run_assemble_partials.py combines them into
paths.grid_output_file, deficit(nele, spd, dir).

Full run, single process, all speeds and directions, then assembly (and
masking with run_mask_deficits.py, if paths.masked_output_file is set):
    python run_make_deficits.py --config config.yaml

Slurm array run, one task per wind speed (see slurm/submit_make_deficits.sh):
    python run_make_deficits.py --config config.yaml --speed-index $SLURM_ARRAY_TASK_ID
    python run_assemble_partials.py --config config.yaml   # after all indices complete
    python run_mask_deficits.py --config config.yaml
"""
import argparse
import multiprocessing as mp
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import CRS, Transformer

from py_wake.flow_map import Points
from py_wake.wind_turbines import WindTurbine, WindTurbines
from py_wake.wind_turbines.power_ct_functions import PowerCtTabular
from py_wake.wind_turbines.generic_wind_turbines import GenericWindTurbine
from py_wake.wind_farm_models.engineering_models import PropagateDownwind, All2AllIterative
from py_wake.deficit_models.gaussian import NiayifarGaussianDeficit
from py_wake.deficit_models.selfsimilarity import SelfSimilarityDeficit2020
from py_wake.deficit_models.rathmann import RathmannScaled
from py_wake.superposition_models import LinearSum
from py_wake.turbulence_models import STF2017TurbulenceModel
from py_wake.examples.data.hornsrev1 import Hornsrev1Site

import run_assemble_partials
import run_mask_deficits
import utils

# config.yaml model.blockage options
BLOCKAGE_MODELS = {
    'selfsimilarity2020': SelfSimilarityDeficit2020,
    'rathmann_scaled': RathmannScaled,
}


def capacity_to_type(cap):
    """Map a turbine nameplate capacity (MW) to a fleet index (see
    build_reference_fleet), for turbines.definition: capacity_classes."""
    if np.isnan(cap) or cap <= 12:
        return 0   # DTU 10MW
    elif cap <= 20:
        return 1   # IEA 15MW
    else:
        return 2   # IEA 22MW


def build_reference_fleet(defn_dir):
    """Load the three reference turbine definitions used by
    turbines.definition: capacity_classes and combine them into a single
    WindTurbines fleet. List order defines the fleet index returned by
    capacity_to_type().
    """
    defn_dir = Path(defn_dir)

    df = pd.read_excel(defn_dir / 'IEA-15-240-RWT/Documentation/IEA-15-240-RWT_tabular.xlsx',
                        sheet_name='Rotor Performance')
    iea15 = WindTurbine(name='IEA-15MW-240_RWT', diameter=240, hub_height=150,
                         powerCtFunction=PowerCtTabular(df['Wind [m/s]'], df['Power [MW]'], 'MW',
                                                         df['Thrust Coefficient [-]']))

    df = pd.read_excel(defn_dir / 'IEA-22-280-RWT/Documentation/IEA-22-280-RWT_tabular.xlsx',
                        sheet_name='Rotor Performance - WISDEM')
    iea22 = WindTurbine(name='IEA_22MW_280_RWT', diameter=280, hub_height=170,
                         powerCtFunction=PowerCtTabular(df['Wind [m/s]'], df['Power [MW]'], 'MW',
                                                         df['Thrust Coefficient [-]']))

    df = pd.read_csv(defn_dir / 'dtu10.csv')
    dtu10 = WindTurbine(name='DTU_10_MW', diameter=178.3, hub_height=119,
                         powerCtFunction=PowerCtTabular(df['Wind speed'], df['Power'], 'kW', df['CT']))

    return WindTurbines.from_WindTurbine_lst([dtu10, iea15, iea22])


def build_generic_fleet(turbines, tcfg):
    """One PyWake GenericWindTurbine per unique (capacity, rotor diameter) pair
    in turbines, with the hub tcfg['hub_clearance'] m above the rotor tip's
    lowest point (hub = D/2 + clearance, which matches the DTU 10MW, IEA 15MW
    and IEA 22MW reference turbines). Returns the fleet and each turbine's
    index into it.
    """
    gcfg = tcfg['generic']
    pairs = turbines.groupby(['Capacity', 'RotorDiameter'], sort=True).ngroup().to_numpy()
    wt_lst = []
    for cap, diam in turbines[['Capacity', 'RotorDiameter']].drop_duplicates().sort_values(
            ['Capacity', 'RotorDiameter']).itertuples(index=False):
        wt_lst.append(GenericWindTurbine(
            name=f'G{cap:g}MW_D{diam:g}', diameter=diam, hub_height=diam / 2 + tcfg['hub_clearance'],
            power_norm=cap * 1000, max_cp=gcfg['max_cp'], constant_ct=gcfg['constant_ct'],
            ws_cutin=gcfg['ws_cutin'], ws_cutout=gcfg['ws_cutout'], ct_idle=0,
        ))
    print(f'{len(wt_lst)} generic turbine types: {", ".join(wt.name() for wt in wt_lst)}')
    return WindTurbines.from_WindTurbine_lst(wt_lst), pairs


def build_turbine_fleet(turbines, tcfg, defn_dir):
    """WindTurbines fleet and per-turbine type indices for turbines.definition
    (generic: one type per capacity/diameter pair; capacity_classes: the three
    reference turbines chosen by capacity).
    """
    if tcfg['definition'] == 'generic':
        return build_generic_fleet(turbines, tcfg)
    type_indices = pd.to_numeric(turbines['Capacity'], errors='coerce').apply(capacity_to_type).to_numpy()
    return build_reference_fleet(defn_dir), type_indices


def project_turbines(turbines, crs):
    transformer = Transformer.from_crs(utils.LONLAT_CRS, crs, always_xy=True)
    return np.asarray(transformer.transform(turbines['Longitude'], turbines['Latitude'])).T


def build_wind_farm_model(wts, mcfg):
    """PyWake wind farm model: Niayifar Gaussian wakes with STF2017 added
    turbulence, plus a blockage model if model.blockage is set. Blockage needs
    All2AllIterative (turbines also affect the flow upstream of them), which
    is slower and holds turbine x turbine arrays in memory; without it
    PropagateDownwind is used, as before.
    """
    site = Hornsrev1Site()
    kw = dict(wake_deficitModel=NiayifarGaussianDeficit(), turbulenceModel=STF2017TurbulenceModel())
    if mcfg['blockage'] is None:
        return PropagateDownwind(site, wts, **kw)
    if mcfg['blockage'] not in BLOCKAGE_MODELS:
        raise ValueError(f'model.blockage must be null or one of {sorted(BLOCKAGE_MODELS)}, '
                         f'got {mcfg["blockage"]!r}')
    blockage = BLOCKAGE_MODELS[mcfg['blockage']](upstream_only=mcfg['blockage_upstream_only'])
    return All2AllIterative(site, wts, superpositionModel=LinearSum(), blockage_deficitModel=blockage, **kw)


def fleet_has_thrust(wts, type_indices, ws):
    """Whether any turbine type in use has non-zero thrust at wind speed ws -
    if not (below cut-in, above cut-out) there's no wake or blockage at all."""
    if ws <= 0:
        return False
    types = np.unique(type_indices)
    return bool(np.any(wts.ct(np.full(len(types), float(ws)), type=types) > 0))


def get_deficit(wd, ws, wf_model, t_xy, type_indices, pts, height, memory_GB):
    """Wind speed as a fraction of freestream (1 = no change, 0.8 = 20%
    reduction) for one direction/speed, averaged over each element's sample
    points -> shape (n_ele,), with unsampled elements set to 1.
    """
    sim_result = wf_model(t_xy[:, 0], t_xy[:, 1], type=type_indices, wd=wd, ws=ws)
    flow_map = sim_result.flow_map(Points(pts['x'], pts['y'], np.full(len(pts['x']), float(height))),
                                   memory_GB=memory_GB)
    ratio = flow_map.WS_eff.values.reshape(-1) / ws
    out = np.ones(pts['n_ele'])
    out[pts['sel']] = ratio.reshape(-1, pts['k']).mean(axis=1)
    return out


# multiprocessing.Pool initializer: stashes the (large, not-cheaply-picklable-
# per-call) model/point objects once per worker process instead of on every task.
_worker_state = {}


def _init_worker(wf_model, t_xy, type_indices, pts, height, memory_GB):
    _worker_state.update(wf_model=wf_model, t_xy=t_xy, type_indices=type_indices,
                         pts=pts, height=height, memory_GB=memory_GB)


def _get_deficit_worker(item):
    dir_index, wd, ws = item
    return dir_index, get_deficit(wd, ws, **_worker_state)


def compute_partial(path, speed_index, ws, dir_div, wts, wf_model, t_xy, type_indices, pts, height,
                    memory_GB, workers, attrs):
    """Compute one wind speed's deficits for every direction into the partial
    file at path, writing each direction as soon as it's ready (rather than
    only once every direction is done), so a crash only loses whichever
    directions were still in flight. Resumes a partial left by an earlier run.
    """
    utils.init_partial(path, pts['n_ele'], dir_div, ws, speed_index, attrs)
    pending = utils.get_pending_dir_indices(path)
    if not pending:
        print(f'{path.name}: all directions already computed, nothing to do')
        return
    if len(pending) < len(dir_div):
        print(f'{path.name}: resuming, {len(dir_div) - len(pending)} of {len(dir_div)} directions already done')

    if not fleet_has_thrust(wts, type_indices, ws):
        print(f'{path.name}: no turbine has any thrust at {ws} m/s - writing deficit = 1')
        for i in pending:
            utils.write_partial_direction(path, i, np.ones(pts['n_ele']))
        return

    pool_inp = [(i, dir_div[i], ws) for i in pending]
    initargs = (wf_model, t_xy, type_indices, pts, height, memory_GB)
    with mp.Pool(workers, initializer=_init_worker, initargs=initargs) as pool:
        for n, (dir_index, deficit) in enumerate(pool.imap_unordered(_get_deficit_worker, pool_inp)):
            utils.write_partial_direction(path, dir_index, deficit)
            print(f'  {ws} m/s direction {dir_div[dir_index]} done ({n + 1}/{len(pending)})', flush=True)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yaml', help='Path to config YAML file')
    parser.add_argument('--speed-index', type=int, default=None,
                        help='Only compute this one index into the speed divisions '
                             '(e.g. $SLURM_ARRAY_TASK_ID) and write its partial file, for a later '
                             'run_assemble_partials.py. Without it every speed is computed and the '
                             'partials are assembled at the end.')
    parser.add_argument('--year', type=int, default=None,
                        help='Override turbines.year from the config: only include turbines '
                             'built in or before this year.')
    parser.add_argument('--workers', type=int, default=None,
                        help='Override multiprocessing.workers from the config '
                             '(e.g. $SLURM_CPUS_PER_TASK).')
    return parser.parse_args()


def main():
    args = parse_args()
    cfg = utils.load_config(args.config)
    paths = cfg['paths']

    speed_div = np.arange(0, cfg['wind']['max_speed'], cfg['wind']['speed_step'])
    dir_div = np.arange(0, 360, cfg['wind']['direction_step'])
    tcfg = utils.get_turbine_config(cfg, args.year)
    pcfg = utils.get_points_config(cfg)
    mcfg = utils.get_model_config(cfg)
    workers = args.workers or cfg['multiprocessing']['workers']

    crs = utils.resolve_points_crs(pcfg, paths['model_grid_file'])
    pts = utils.load_model_points(paths['model_grid_file'], crs, pcfg['samples_per_element'],
                                  pcfg['subset_bbox'])
    print(f'PyWake running in {crs}: {len(pts["sel"])} of {pts["n_ele"]} elements, '
          f'{pts["k"]} point(s) each, at {pcfg["height"]} m')

    turbines = utils.load_turbines(paths['turbine_locations'], tcfg)
    wts, type_indices = build_turbine_fleet(turbines, tcfg, paths['definitions_dir'])
    t_xy = project_turbines(turbines, crs)
    wf_model = build_wind_farm_model(wts, mcfg)
    print(f'{len(turbines)} turbines, {type(wf_model).__name__}, blockage: {mcfg["blockage"]}')

    # Everything that changes the result - partials made with different
    # settings are refused rather than mixed (see utils.init_partial()).
    attrs = {**utils.turbine_attrs(tcfg),
             'deficit_crs': CRS.from_user_input(crs).to_string(),
             'height': float(pcfg['height']),
             'samples_per_element': int(pcfg['samples_per_element']),
             'subset_bbox': 'none' if pcfg['subset_bbox'] is None else str(list(pcfg['subset_bbox'])),
             'blockage': str(mcfg['blockage']),
             'blockage_upstream_only': int(bool(mcfg['blockage_upstream_only']))}

    partial_dir = Path(paths['partial_dir'])
    partial_dir.mkdir(parents=True, exist_ok=True)
    indices = [args.speed_index] if args.speed_index is not None else range(len(speed_div))
    for i in indices:
        print(f'Speed index {i}: {speed_div[i]} m/s', flush=True)
        compute_partial(partial_dir / f'part_{i:04d}.nc', i, speed_div[i], dir_div, wts, wf_model, t_xy,
                        type_indices, pts, pcfg['height'], mcfg['flow_map_memory_GB'], workers, attrs)

    if args.speed_index is None:
        run_assemble_partials.assemble(partial_dir, paths['model_grid_file'], paths['grid_output_file'])
        if paths.get('masked_output_file'):
            run_mask_deficits.mask_file(paths['grid_output_file'], paths['masked_output_file'],
                                        paths['model_grid_file'], paths['turbine_locations'], tcfg,
                                        utils.get_mask_config(cfg))


if __name__ == '__main__':
    main()
