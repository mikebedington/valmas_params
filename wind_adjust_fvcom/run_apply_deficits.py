#!/usr/bin/env python
"""
Apply wind deficits (deficit(nele, spd, dir) on the FVCOM grid, from
run_assemble_partials.py / run_mask_deficits.py) to an FVCOM wind forcing
file, writing a new file and leaving the input untouched.

For each time and element the wind speed is scaled by the deficit for the
nearest direction bin, interpolated linearly between speed bins; u and v are
both scaled, so the wind direction is unchanged. The wind direction is
rotated into the deficit's direction convention by the deficit file's
dir_offset variable (see utils.apply_grid_deficits()).

The output is a copy of the input with only the two wind variables changed
(every other variable and attribute is kept as it is). It's processed in
blocks of elements x time steps, so memory stays at roughly
  ele_block x n_spd x n_dir x 2 bytes  (deficits; ~0.8 GB for 20,000 elements)
  + a few x time_block x ele_block x 8 bytes  (winds)
whatever the size of the grid or the length of the wind file.

Usage:
    python run_apply_deficits.py --deficit outputs/new_grid/future_deficit_masked.nc \\
        --wind wnd_2019.nc --output wnd_2019_future.nc
"""
import argparse
import shutil
import time
from pathlib import Path

import netCDF4 as nc
import numpy as np

import utils

# Other variables some FVCOM wind files carry that are NOT changed here.
OTHER_WIND_VARS = ('U10', 'V10', 'uwind_stress', 'vwind_stress', 'wind_speed')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--deficit', required=True, help='Deficit file (use the *_masked.nc one)')
    parser.add_argument('--wind', required=True, help='FVCOM wind forcing file to adjust (not changed)')
    parser.add_argument('--output', required=True, help='Adjusted wind forcing file to write')
    parser.add_argument('--u-var', default='uwind_speed', help='Eastward (x) wind variable, (time, nele)')
    parser.add_argument('--v-var', default='vwind_speed', help='Northward (y) wind variable, (time, nele)')
    parser.add_argument('--ele-block', type=int, default=20000, help='Elements processed at once')
    parser.add_argument('--time-block', type=int, default=744, help='Time steps processed at once')
    parser.add_argument('--overwrite', action='store_true', help='Replace --output if it exists')
    return parser.parse_args()


def main():
    args = parse_args()
    wind_f, out_f = Path(args.wind), Path(args.output)
    if wind_f.resolve() == out_f.resolve():
        raise ValueError('--output must be a different file from --wind')
    if out_f.exists() and not args.overwrite:
        raise FileExistsError(f'{out_f} exists - pass --overwrite to replace it')

    with nc.Dataset(args.deficit) as dds, nc.Dataset(wind_f) as wds:
        for name in (args.u_var, args.v_var):
            if name not in wds.variables:
                raise KeyError(f'{wind_f} has no variable {name} (set --u-var/--v-var)')
            if wds[name].dimensions != ('time', 'nele'):
                raise ValueError(f'{name} has dimensions {wds[name].dimensions}, expected (time, nele)')
        n_time, n_ele = wds[args.u_var].shape
        if n_ele != dds.dimensions['nele'].size:
            raise ValueError(f'{wind_f} has {n_ele} elements but {args.deficit} has '
                             f'{dds.dimensions["nele"].size} - they must be on the same grid')
        if 'mask_factor' not in dds.variables:
            print(f'Warning: {args.deficit} is not masked (no mask_factor) - the *_masked.nc file '
                  'is normally the one to apply')
        if not dds['spd_done'][:].all():
            raise ValueError(f'{args.deficit} has speeds not written yet (spd_done == 0)')
        others = [v for v in OTHER_WIND_VARS if v in wds.variables]
        if others:
            print(f'Note: {wind_f} also has {others} - these are NOT adjusted')

    print(f'Copying {wind_f} -> {out_f}')
    out_f.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(wind_f, out_f)

    t0 = time.time()
    with nc.Dataset(args.deficit) as dds, nc.Dataset(out_f, 'r+') as wds:
        info = utils.read_deficit_info(dds)
        var = info.pop('var')
        dir_offset = info.pop('dir_offset')
        uvar, vvar = wds[args.u_var], wds[args.v_var]
        for e0 in range(0, n_ele, args.ele_block):
            e = slice(e0, min(e0 + args.ele_block, n_ele))
            deficit = var[e]
            for t0_ in range(0, n_time, args.time_block):
                t = slice(t0_, min(t0_ + args.time_block, n_time))
                u_red, v_red = utils.reduce_winds(np.asarray(uvar[t, e], dtype=float),
                                                  np.asarray(vvar[t, e], dtype=float),
                                                  deficit, dir_offset=dir_offset[e], **info)
                uvar[t, e] = u_red
                vvar[t, e] = v_red
            print(f'  elements {e.start}-{e.stop - 1} of {n_ele} done ({time.time() - t0:.0f}s)', flush=True)
        history = getattr(wds, 'history', '')
        wds.history = (history + '\n' if history else '') + (
            f'{time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC: {args.u_var}/{args.v_var} reduced by '
            f'wind-farm wake deficits from {Path(args.deficit).name} (run_apply_deficits.py)')
        wds.wake_deficit_file = str(Path(args.deficit).name)
    print(f'Wrote {out_f}')


if __name__ == '__main__':
    main()
