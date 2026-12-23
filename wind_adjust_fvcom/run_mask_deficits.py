#!/usr/bin/env python
"""
Remove the unrealistic far-field and over-land parts of an assembled
deficit(nele, spd, dir) file (from run_assemble_partials.py), writing a new,
masked file and leaving the input untouched.

PyWake's Gaussian wakes never quite die away and it has no land, so summed
over thousands of turbines they reach hundreds of km and cross Great Britain
into the Irish Sea and Channel. For each element and direction bin this
searches upwind (against the wind) for the nearest turbine inside a cone that
widens with distance (mask.near_km + mask.lateral_spread x distance), and:

- if there's none within mask.max_distance_km, the wake is removed;
- if the upwind path leaves the FVCOM mesh (land, or outside the domain) for
  more than mask.max_land_crossing_km in a row before reaching one, the wake
  is removed;
- otherwise the wake reduction is scaled by a factor tapering linearly from 1
  at max_distance_km - taper_km to 0 at max_distance_km of that turbine.

deficit_masked = 1 - mask_factor * (1 - deficit), with mask_factor(nele, dir)
stored in the output. The deficit is the sum over every turbine, so this can
only keep or drop each (element, direction) as a whole: where a turbine is
close upwind, distant contributions to the same element are kept too. The
land check follows the straight upwind line from the element, not the exact
path from each turbine in the cone.

Usage:
    python run_mask_deficits.py --config config.yaml
    python run_mask_deficits.py --config config.yaml --input present_deficit.nc \\
        --output present_deficit_masked.nc
"""
import argparse
import shutil
import time
from pathlib import Path

import matplotlib.tri as mtri
import netCDF4 as nc
import numpy as np
from pyproj import Transformer

import utils
from run_assemble_partials import pack_int16


def water_raster(grid_file, crs, res):
    """Boolean raster (ny, nx) of cells whose centre lies inside the FVCOM
    mesh, in crs at resolution res (m), plus its origin."""
    with nc.Dataset(grid_file) as ds:
        lon, lat = ds['lon'][:].data.astype(np.float64), ds['lat'][:].data.astype(np.float64)
        tri = ds['nv'][:].data.T - 1
    nx_, ny_ = Transformer.from_crs(utils.LONLAT_CRS, crs, always_xy=True).transform(lon, lat)
    x0, y0 = nx_.min() - res, ny_.min() - res
    xs = np.arange(x0, nx_.max() + res, res) + res / 2
    ys = np.arange(y0, ny_.max() + res, res) + res / 2
    finder = mtri.Triangulation(nx_, ny_, tri).get_trifinder()
    water = np.stack([finder(xs, np.full_like(xs, yv)) >= 0 for yv in ys])
    return water, x0, y0


def mask_factors(ex, ey, tx, ty, dirs, water, wx0, wy0, mcfg):
    """mask_factor(nele, dir): see the module docstring."""
    step = mcfg['resolution_km'] * 1e3
    d_max, taper = mcfg['max_distance_km'] * 1e3, mcfg['taper_km'] * 1e3
    max_land, near, spread = mcfg['max_land_crossing_km'] * 1e3, mcfg['near_km'] * 1e3, mcfg['lateral_spread']
    k_near, k_max = int(np.ceil(near / step)), int(np.ceil(d_max / step))
    ny_, nx_ = water.shape
    factor = np.zeros((len(ex), len(dirs)), dtype=np.float32)

    for j, wd in enumerate(dirs):
        # Rotated coordinates: a increases towards where the wind comes from,
        # c across the wind.
        sn, cs = np.sin(np.radians(wd)), np.cos(np.radians(wd))
        ta, tc = tx * sn + ty * cs, tx * cs - ty * sn
        ea, ec = ex * sn + ey * cs, ex * cs - ey * sn

        # Turbine counts on an (a, c) raster, cumulative across c, so the
        # number in any cross-wind window of one a-row is a difference.
        a0 = min(ta.min(), ea.min()) - near - step
        c0 = min(tc.min(), ec.min()) - near - d_max * spread - step
        n_a = int((max(ta.max(), ea.max()) + d_max - a0) / step) + 2
        n_c = int((max(tc.max(), ec.max()) + near + d_max * spread - c0) / step) + 2
        counts = np.zeros((n_a, n_c + 1), dtype=np.int32)
        np.add.at(counts, (((ta - a0) / step).astype(int), ((tc - c0) / step).astype(int) + 1), 1)
        cum = np.cumsum(counts, axis=1)

        found = np.full(len(ex), np.nan)
        blocked = np.zeros(len(ex), dtype=bool)
        land_run = np.zeros(len(ex))
        for k in range(-k_near, k_max + 1):
            dist = k * step
            if k > 0:
                # Advance along the upwind line and track the land stretch
                ix = np.floor((ex + dist * sn - wx0) / step).astype(int)
                iy = np.floor((ey + dist * cs - wy0) / step).astype(int)
                inside = (ix >= 0) & (ix < nx_) & (iy >= 0) & (iy < ny_)
                wet = np.zeros(len(ex), dtype=bool)
                wet[inside] = water[iy[inside], ix[inside]]
                land_run = np.where(wet, 0, land_run + step)
                blocked |= land_run > max_land
            todo = np.flatnonzero(np.isnan(found) & ~blocked)
            if not len(todo):
                break
            half = near + spread * max(dist, 0)
            row = ((ea[todo] + dist - a0) / step).astype(int)
            lo = np.clip(((ec[todo] - half - c0) / step).astype(int), 0, n_c)
            hi = np.clip(((ec[todo] + half - c0) / step).astype(int) + 1, 0, n_c)
            hit = (cum[row, hi] - cum[row, lo]) > 0
            found[todo[hit]] = max(dist, 0)

        f = np.clip((d_max - found) / taper, 0, 1) if taper > 0 else (found <= d_max).astype(float)
        factor[:, j] = np.nan_to_num(f, nan=0.0)
    return factor


def mask_file(in_f, out_f, grid_file, locations_csv, tcfg, mcfg):
    with nc.Dataset(in_f) as ds:
        if 'mask_factor' in ds.variables:
            raise ValueError(f'{in_f} is already masked')
        if not ds['spd_done'][:].all():
            print(f'Warning: {in_f} has speeds not written yet - they are masked as they are')
        year = ds.getncattr('turbine_year')
        crs = ds.getncattr('deficit_crs')
        dirs = ds['dir'][:].data.astype(float)
        lonc, latc = ds['lonc'][:].data.astype(np.float64), ds['latc'][:].data.astype(np.float64)

    turbines = utils.load_turbines(locations_csv, {**tcfg, 'year': None if year == 'all' else int(year)})
    to_crs = Transformer.from_crs(utils.LONLAT_CRS, crs, always_xy=True)
    tx, ty = to_crs.transform(turbines['Longitude'].to_numpy(), turbines['Latitude'].to_numpy())
    ex, ey = to_crs.transform(lonc, latc)

    t0 = time.time()
    water, wx0, wy0 = water_raster(grid_file, crs, mcfg['resolution_km'] * 1e3)
    print(f'Water mask {water.shape[1]} x {water.shape[0]} cells, {water.mean():.0%} water ({time.time() - t0:.0f}s)')
    t0 = time.time()
    factor = mask_factors(ex, ey, tx, ty, dirs, water, wx0, wy0, mcfg)
    print(f'Mask factors for {len(ex)} elements x {len(dirs)} directions ({time.time() - t0:.0f}s): '
          f'{(factor == 1).mean():.1%} kept, {((factor > 0) & (factor < 1)).mean():.1%} tapered, '
          f'{(factor == 0).mean():.1%} removed')

    Path(out_f).parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(in_f, out_f)
    with nc.Dataset(out_f, 'r+') as ds:
        var = ds['deficit']
        packed = var.dtype == np.int16
        var.set_auto_maskandscale(False)
        scale, offset = float(getattr(var, 'scale_factor', 1.0)), float(getattr(var, 'add_offset', 0.0))
        for i in range(len(ds.dimensions['spd'])):
            raw = var[:, i, :]
            d = raw * scale + offset if packed else raw.astype(np.float64)
            if packed:
                d[raw == var._FillValue] = np.nan
            d = 1 - factor * (1 - d)
            var[:, i, :] = pack_int16(d) if packed else d.astype(np.float32)

        v = ds.createVariable('mask_factor', 'f4', ('nele', 'dir'), zlib=True, complevel=4)
        v.long_name = ('factor the wake reduction was scaled by (1 = kept, 0 = removed): '
                       'deficit = 1 - mask_factor * (1 - unmasked deficit)')
        v[:] = factor
        ds.setncatts({'mask_source_file': str(in_f),
                      **{f'mask_{k}': float(v) for k, v in mcfg.items()}})
    print(f'Wrote {out_f}')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yaml', help='Path to config YAML file')
    parser.add_argument('--input', help='Deficit file to mask (default paths.grid_output_file)')
    parser.add_argument('--output', help='Masked output (default paths.masked_output_file, or '
                                         '<input>_masked.nc)')
    parser.add_argument('--grid-file', help='FVCOM grid file (default paths.model_grid_file)')
    return parser.parse_args()


def main():
    args = parse_args()
    cfg = utils.load_config(args.config)
    paths = cfg['paths']
    in_f = Path(args.input or paths['grid_output_file'])
    out_f = Path(args.output or paths.get('masked_output_file') or in_f.with_name(in_f.stem + '_masked.nc'))
    if out_f.resolve() == in_f.resolve():
        raise ValueError('The masked output must be a different file from the input')
    mask_file(in_f, out_f, args.grid_file or paths['model_grid_file'], paths['turbine_locations'],
              utils.get_turbine_config(cfg), utils.get_mask_config(cfg))


if __name__ == '__main__':
    main()
