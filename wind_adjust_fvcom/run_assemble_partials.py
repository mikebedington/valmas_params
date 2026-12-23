#!/usr/bin/env python
"""
Assemble the per-speed partial deficit files written by run_make_deficits.py
(deficit(point, dir) on the FVCOM grid's elements, one file per wind speed)
into a single netCDF: deficit(nele, spd, dir).

The deficit is stored packed as int16 (resolution ~3e-5, i.e. far below
anything meaningful for a wind speed fraction) with zlib compression;
xarray/netCDF4 unpack it back to floats automatically on read. Use
--dtype float32 to store unpacked floats.

The output also holds dir_offset(nele): the rotation from the model grid's
north to the north of the CRS PyWake ran in, which utils.apply_grid_deficits()
adds to the model's wind direction before picking a direction bin (zero when
PyWake ran in the model's own projection, points.crs: model).

The output is resumable: each speed is flagged as done once written, so a
rerun after a crash/walltime kill only processes the remaining partials.
Partials that still have uncomputed (NaN) directions are skipped and left
not done.

Usage:
    python run_assemble_partials.py --config config.yaml
    python run_assemble_partials.py --config config.yaml --output deficit_on_grid.nc --overwrite
"""
import argparse
import time
from pathlib import Path

import netCDF4 as nc
import numpy as np

import utils

# int16 packing: value = packed * PACK_SCALE + PACK_OFFSET. Centring on 1 with
# a power-of-two scale makes 1 (no wake effect, most of the domain) exactly
# representable as packed 0, and covers deficits in ~(0, 2) at a resolution of
# ~3e-5 (max rounding error ~1.5e-5 of the freestream speed).
INT16_FILL = np.int16(-32768)
PACK_OFFSET = 1.0
PACK_SCALE = 2.0 ** -15
PACK_MIN, PACK_MAX = PACK_OFFSET - 32767 * PACK_SCALE, PACK_OFFSET + 32767 * PACK_SCALE

# Settings recorded by run_make_deficits.py that must match across partials
RUN_ATTRS = ('turbine_year', 'turbine_definition', 'deficit_crs', 'height', 'samples_per_element',
             'subset_bbox', 'blockage', 'blockage_upstream_only')


def read_partial_headers(partial_dir):
    """(speed, speed_index, path, attrs) for every partial file, sorted by speed."""
    parts = sorted(Path(partial_dir).glob('part_*.nc'))
    if not parts:
        raise FileNotFoundError(f'No partial files found in {partial_dir}')
    headers = []
    for path in parts:
        with nc.Dataset(path) as ds:
            attrs = {k: ds.getncattr(k) for k in RUN_ATTRS if k in ds.ncattrs()}
            headers.append((float(ds.getncattr('speed')), int(ds.getncattr('speed_index')), path, attrs))
    headers.sort(key=lambda h: h[0])
    return headers


def read_partial_coords(path):
    with nc.Dataset(path) as ds:
        return len(ds.dimensions['point']), ds['dir'][:]


def read_model_elements(grid_file):
    with nc.Dataset(grid_file) as ds:
        return {k: ds[k][:].data for k in ('lonc', 'latc', 'xc', 'yc')}


def pack_int16(values):
    packed = np.round((values - PACK_OFFSET) / PACK_SCALE)
    packed = np.clip(packed, -32767, 32767).astype(np.int16)
    packed[np.isnan(values)] = INT16_FILL
    return packed


def create_output(out_f, ele, speeds, dirs, dir_offset, dtype, complevel, grid_file, model_crs, attrs):
    n_ele = len(ele['lonc'])
    Path(out_f).parent.mkdir(parents=True, exist_ok=True)
    ds = nc.Dataset(out_f, 'w')
    try:
        ds.createDimension('nele', n_ele)
        ds.createDimension('spd', len(speeds))
        ds.createDimension('dir', len(dirs))

        v = ds.createVariable('spd', 'f4', ('spd',))
        v.units = 'm s-1'
        v.long_name = 'freestream wind speed bin'
        v[:] = speeds
        v = ds.createVariable('dir', 'f4', ('dir',))
        v.units = 'degrees'
        v.long_name = (f'wind direction bin: direction the wind blows from, clockwise from the grid north '
                       f'of {attrs["deficit_crs"]} (PyWake convention)')
        v[:] = dirs

        for key, units in (('lonc', 'degrees_east'), ('latc', 'degrees_north'), ('xc', 'meters'), ('yc', 'meters')):
            v = ds.createVariable(key, 'f4', ('nele',))
            v.units = units
            v[:] = ele[key]
        ds['xc'].long_name = f'model grid x ({model_crs})'
        ds['yc'].long_name = f'model grid y ({model_crs})'

        v = ds.createVariable('dir_offset', 'f4', ('nele',))
        v.units = 'degrees'
        v.long_name = (f'rotation (clockwise) from the model grid north ({model_crs}) to the grid north '
                       f'of {attrs["deficit_crs"]}: deficit dir = model wind direction + dir_offset')
        v[:] = dir_offset

        chunks = (min(n_ele, 8192), 1, len(dirs))
        if dtype == 'int16':
            v = ds.createVariable('deficit', 'i2', ('nele', 'spd', 'dir'), zlib=True, complevel=complevel,
                                  shuffle=True, chunksizes=chunks, fill_value=INT16_FILL)
            v.scale_factor = np.float32(PACK_SCALE)
            v.add_offset = np.float32(PACK_OFFSET)
        else:
            v = ds.createVariable('deficit', 'f4', ('nele', 'spd', 'dir'), zlib=True, complevel=complevel,
                                  shuffle=True, chunksizes=chunks, fill_value=np.float32(np.nan))
        v.long_name = 'wind speed as a fraction of freestream (1 = no wake effect)'
        v.coordinates = 'lonc latc'

        v = ds.createVariable('spd_done', 'i1', ('spd',))
        v.long_name = 'flag: deficit for this speed has been written (1) or not (0)'
        v[:] = 0

        ds.title = 'PyWake wind deficits on the FVCOM model grid'
        ds.location = 'element'
        ds.source_grid_file = str(grid_file)
        ds.method = (f'PyWake flow map at {attrs["samples_per_element"]} point(s) per element '
                     f'(equal-weight mean), {attrs["height"]} m above sea level')
        ds.setncatts(attrs)
    finally:
        ds.close()


def check_output_matches(out_f, speeds, dirs, n_ele, attrs):
    with nc.Dataset(out_f) as ds:
        if 'nele' not in ds.dimensions or len(ds.dimensions['nele']) != n_ele:
            raise ValueError(f'{out_f} exists but is not on the same grid - remove it or pass --overwrite')
        if not np.allclose(ds['dir'][:], dirs):
            raise ValueError(f'{out_f} exists with different direction bins - remove it or pass --overwrite')
        missing = [s for s in speeds if not np.isclose(ds['spd'][:], s).any()]
        if missing:
            raise ValueError(f'{out_f} exists but has no slot for speed(s) {missing} - '
                             'remove it or pass --overwrite')
        existing = {k: ds.getncattr(k) for k in attrs if k in ds.ncattrs()}
        if existing != attrs:
            raise ValueError(f'{out_f} was made with {existing}, not {attrs} - remove it or pass --overwrite')


def assemble(partial_dir, grid_file, out_f, dtype='int16', complevel=4, overwrite=False):
    headers = read_partial_headers(partial_dir)
    speeds = np.array([h[0] for h in headers])
    indices = [h[1] for h in headers]
    gaps = sorted(set(range(max(indices) + 1)) - set(indices))
    print(f'Found {len(headers)} partial(s) in {partial_dir}, speeds {speeds.min()}-{speeds.max()} m/s')
    if gaps:
        print(f'Warning: no partials for speed indices {gaps} - these speeds will be absent from the output')

    n_pts, dirs = read_partial_coords(headers[0][2])
    attrs = headers[0][3]
    for _, _, path, a in headers[1:]:
        n, d = read_partial_coords(path)
        if n != n_pts or not np.array_equal(d, dirs):
            raise ValueError(f'{path} has different points/directions to {headers[0][2]}')
        if a != attrs:
            raise ValueError(f'{path} was made with {a}, but {headers[0][2]} with {attrs}')

    ele = read_model_elements(grid_file)
    if len(ele['lonc']) != n_pts:
        raise ValueError(f'Partials have {n_pts} points but {grid_file} has {len(ele["lonc"])} elements')
    model_crs = utils.model_grid_crs(grid_file)
    dir_offset = utils.north_rotation(ele['lonc'], ele['latc'], model_crs, attrs['deficit_crs'])
    print(f'Model grid north -> {attrs["deficit_crs"]} north: {dir_offset.min():.2f} to {dir_offset.max():.2f} deg')

    if overwrite or not Path(out_f).exists():
        create_output(out_f, ele, speeds, dirs, dir_offset, dtype, complevel, grid_file, model_crs, attrs)
    else:
        check_output_matches(out_f, speeds, dirs, n_pts, attrs)
        print(f'Resuming into existing {out_f}')

    with nc.Dataset(out_f, 'r+') as ds:
        out_spd = ds['spd'][:]
        var = ds['deficit']
        packed = var.dtype == np.int16
        if packed:
            var.set_auto_maskandscale(False)

        for n, (ws, _, path, _) in enumerate(headers):
            s = int(np.flatnonzero(np.isclose(out_spd, ws))[0])
            if ds['spd_done'][s]:
                print(f'[{n + 1}/{len(headers)}] {path.name} ({ws} m/s) already done, skipping')
                continue

            t0 = time.time()
            with nc.Dataset(path) as part:
                deficit = part['deficit'][:].astype(np.float64)

            pending = np.isnan(deficit).all(axis=0)
            if pending.any():
                print(f'[{n + 1}/{len(headers)}] Warning: {path.name} ({ws} m/s) has {pending.sum()} '
                      f'uncomputed direction(s) {dirs[pending].tolist()} - skipped, rerun its speed index')
                continue
            # A speed with wakes in some directions but none at all in others
            # is almost certainly a failed computation, not a real result.
            no_wake = (deficit == 1).all(axis=0)
            if no_wake.any() and not no_wake.all():
                print(f'  Warning: {path.name} ({ws} m/s) has no wake anywhere for direction(s) '
                      f'{dirs[no_wake].tolist()}, but has wakes for the others')

            lo, hi = np.nanmin(deficit), np.nanmax(deficit)
            if packed and (lo < PACK_MIN or hi > PACK_MAX):
                print(f'  Warning: deficit range [{lo:.4f}, {hi:.4f}] exceeds the int16 packing range '
                      f'[{PACK_MIN:.4f}, {PACK_MAX:.4f}] - values clipped')

            var[:, s, :] = pack_int16(deficit) if packed else deficit.astype(np.float32)
            ds['spd_done'][s] = 1
            ds.sync()
            print(f'[{n + 1}/{len(headers)}] {path.name} ({ws} m/s) done in {time.time() - t0:.0f}s, '
                  f'range [{lo:.4f}, {hi:.4f}]')

        not_done = out_spd[ds['spd_done'][:] == 0]
        if len(not_done):
            print(f'Warning: speeds {not_done.tolist()} have no data in {out_f}')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yaml', help='Path to config YAML file')
    parser.add_argument('--partial-dir', help='Override paths.partial_dir from the config')
    parser.add_argument('--grid-file', help='FVCOM grid file (default paths.model_grid_file)')
    parser.add_argument('--output', help='Output netCDF (default paths.grid_output_file)')
    parser.add_argument('--dtype', choices=('int16', 'float32'), default='int16',
                        help='Storage type for the deficit. int16 is packed with scale_factor/'
                             'add_offset (resolution ~3e-5). Default: int16')
    parser.add_argument('--complevel', type=int, default=4, help='zlib compression level (default 4)')
    parser.add_argument('--overwrite', action='store_true',
                        help='Recreate the output file instead of resuming into it')
    return parser.parse_args()


def main():
    args = parse_args()
    cfg = utils.load_config(args.config)
    paths = cfg['paths']
    assemble(args.partial_dir or paths['partial_dir'],
             args.grid_file or paths['model_grid_file'],
             args.output or paths['grid_output_file'],
             args.dtype, args.complevel, args.overwrite)


if __name__ == '__main__':
    main()
