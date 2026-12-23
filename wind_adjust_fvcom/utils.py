from pathlib import Path

import netCDF4 as nc
import numpy as np
import pandas as pd
import yaml
from pyproj import CRS, Transformer

# Turbine locations and model grid lon/lat are WGS84.
LONLAT_CRS = 'EPSG:4326'

# Defaults for config.yaml's turbines: section (see get_turbine_config()).
TURBINE_DEFAULTS = {
    'definition': 'generic',
    'year': None,
    'hub_clearance': 30,
    'max_specific_power': 700,
    'generic': {'max_cp': 0.49, 'constant_ct': 0.8, 'ws_cutin': 3, 'ws_cutout': 25},
}

# Defaults for config.yaml's points: section (see get_points_config()).
POINTS_DEFAULTS = {
    'crs': 'model',              # 'model' = the FVCOM grid's own projection, or e.g. 'EPSG:32631'
    'height': 10,                # height above sea level of the deficit (m)
    'samples_per_element': 4,    # 1 = element centroid only, 4 = mean over the element
    'subset_bbox': None,         # [lon_min, lon_max, lat_min, lat_max]; other elements are set to 1
}

# Defaults for config.yaml's model: section (see get_model_config()).
MODEL_DEFAULTS = {
    'blockage': None,               # None | selfsimilarity2020 | rathmann_scaled
    'blockage_upstream_only': False,
    'flow_map_memory_GB': 1,        # PyWake flow_map chunk size
}

# Defaults for config.yaml's mask: section (see get_mask_config() and
# run_mask_deficits.py).
MASK_DEFAULTS = {
    'max_distance_km': 100,      # wakes from turbines further upwind than this are removed
    'taper_km': 25,              # ... tapering linearly to zero over this last stretch
    'max_land_crossing_km': 10,  # wakes don't survive a longer continuous stretch of land
    'lateral_spread': 0.15,      # cone half-width growth (km per km upwind), ~3 sigma of the wake
    'near_km': 2,                # cone half-width at the element, and how far downwind a turbine may be
    'resolution_km': 1,          # step and raster size for the search
}

# Barycentric weights of the points sampled in each element. 4 points are the
# centroids of the four sub-triangles made by joining the edge midpoints, so
# their (equal-weight) mean is the area mean of anything linear over the
# element and a good approximation of the mean wake deficit across it.
ELEMENT_SAMPLES = {
    1: np.array([[1, 1, 1]]) / 3,
    4: np.array([[2, 2, 2], [4, 1, 1], [1, 4, 1], [1, 1, 4]]) / 6,
}


def load_config(path):
    with open(path) as f:
        return yaml.safe_load(f)

def get_turbine_config(cfg, year=None):
    """config.yaml's turbines: section with defaults filled in for anything
    missing (so older configs without it still work). year, if given (e.g.
    from a --year CLI flag), overrides turbines.year.
    """
    tcfg = {**TURBINE_DEFAULTS, **cfg.get('turbines', {})}
    tcfg['generic'] = {**TURBINE_DEFAULTS['generic'], **tcfg.get('generic', {})}
    if year is not None:
        tcfg['year'] = year
    if tcfg['definition'] not in ('generic', 'capacity_classes'):
        raise ValueError(f"turbines.definition must be 'generic' or 'capacity_classes', got {tcfg['definition']!r}")
    return tcfg


def load_turbines(locations_csv, tcfg):
    """Read the turbine locations CSV, keep only turbines built by
    tcfg['year'] (Year <= year; all turbines if year is None), drop duplicate
    turbines at the same position (keeping the largest), and replace any
    implausible rotor diameters - specific power (capacity / rotor area) above
    tcfg['max_specific_power'] W/m2 - with the most common diameter among
    plausible turbines of the same capacity.
    """
    df = pd.read_csv(locations_csv)

    year = tcfg['year']
    if year is not None:
        n_all = len(df)
        df = df[df['Year'] <= year].reset_index(drop=True)
        print(f'Year <= {year}: using {len(df)} of {n_all} turbines')
        if df.empty:
            raise ValueError(f'No turbines built by {year} in {locations_csv}')

    # Some positions are listed more than once (identical rows, or the same
    # site with different capacity/diameter) - PyWake can't have two turbines
    # in one place, so keep a single turbine per position, the largest one.
    size_cols = [c for c in ('Capacity', 'RotorDiameter') if c in df]
    dup = df.duplicated(['Latitude', 'Longitude'])
    if dup.any():
        n_pos = df[df.duplicated(['Latitude', 'Longitude'], keep=False)].groupby(['Latitude', 'Longitude']).ngroups
        df = (df.sort_values(size_cols, ascending=False, kind='stable')
                .drop_duplicates(['Latitude', 'Longitude']).sort_index().reset_index(drop=True))
        print(f'Warning: {dup.sum()} turbine(s) share a position with another at {n_pos} location(s) - '
              f'keeping only the largest turbine at each')

    if 'RotorDiameter' in df:
        specific_power = df['Capacity'] * 1e6 / (np.pi * (df['RotorDiameter'] / 2) ** 2)
        bad = specific_power > tcfg['max_specific_power']
        if bad.any():
            typical = df[~bad].groupby('Capacity')['RotorDiameter'].agg(lambda d: d.mode().iloc[0])
            for (cap, diam), n in df[bad].groupby(['Capacity', 'RotorDiameter']).size().items():
                if cap not in typical:
                    raise ValueError(f'{n} turbine(s) of {cap} MW have an implausible {diam} m rotor and '
                                     f'there are no other {cap} MW turbines to take a typical diameter from')
                print(f'Warning: {n} turbine(s) of {cap} MW with an implausible {diam} m rotor '
                      f'(> {tcfg["max_specific_power"]} W/m2) - using the typical {typical[cap]} m instead')
            df.loc[bad, 'RotorDiameter'] = df.loc[bad, 'Capacity'].map(typical)
    return df


def turbine_attrs(tcfg):
    """netCDF global attributes recording which turbines/definitions a
    deficit file was made with (netCDF can't store None, hence 'all').
    """
    return {'turbine_year': 'all' if tcfg['year'] is None else int(tcfg['year']),
            'turbine_definition': tcfg['definition']}


def get_points_config(cfg):
    """config.yaml's points: section with defaults filled in."""
    pcfg = {**POINTS_DEFAULTS, **cfg.get('points', {})}
    if pcfg['samples_per_element'] not in ELEMENT_SAMPLES:
        raise ValueError(f'points.samples_per_element must be one of {sorted(ELEMENT_SAMPLES)}, '
                         f'got {pcfg["samples_per_element"]!r}')
    return pcfg


def get_mask_config(cfg):
    """config.yaml's mask: section with defaults filled in."""
    return {**MASK_DEFAULTS, **(cfg.get('mask') or {})}


def get_model_config(cfg):
    """config.yaml's model: section with defaults filled in."""
    return {**MODEL_DEFAULTS, **cfg.get('model', {})}


def model_grid_crs(grid_file):
    """CRS the FVCOM grid (and so its u/v wind components) is defined in:
    its CoordinateProjection for a Cartesian grid, or lon/lat for a
    spherical one.
    """
    with nc.Dataset(grid_file) as ds:
        system = getattr(ds, 'CoordinateSystem', 'Cartesian')
        proj = getattr(ds, 'CoordinateProjection', '').strip()
    if system.lower().startswith('spherical'):
        return LONLAT_CRS
    if not proj:
        raise ValueError(f'{grid_file} is Cartesian but has no CoordinateProjection attribute')
    # FVCOM writes e.g. "proj=utm +ellps=WGS84 +zone=30", without the leading +
    return proj if proj.startswith(('+', 'EPSG:', 'epsg:')) else '+' + proj


def resolve_points_crs(pcfg, grid_file):
    """The projected CRS PyWake runs in: points.crs, where 'model' means the
    FVCOM grid's own projection. Running in the model's projection makes the
    deficit's direction bins line up with the model's own x/y axes, which are
    what a Cartesian FVCOM run applies its u/v wind components along.
    """
    crs = model_grid_crs(grid_file) if pcfg['crs'] == 'model' else pcfg['crs']
    if CRS.from_user_input(crs).is_geographic:
        raise ValueError(f'PyWake needs a projected CRS in metres, but points.crs resolves to {crs} - '
                         'set points.crs to a projection, e.g. a UTM zone')
    return crs


def load_model_points(grid_file, crs, samples_per_element=4, subset_bbox=None):
    """The FVCOM element points PyWake evaluates the flow at, projected to crs.

    Each element is sampled at samples_per_element points (see
    ELEMENT_SAMPLES) placed in the projected plane from the element's node
    positions. If subset_bbox ([lon_min, lon_max, lat_min, lat_max]) is given,
    only elements with their centre inside it are sampled.

    Returns a dict with n_ele (all elements), sel (indices of the sampled
    elements), x/y (sample coordinates, len(sel) * samples_per_element, with
    each element's samples consecutive) and k (samples per element).
    """
    with nc.Dataset(grid_file) as ds:
        lon, lat = ds['lon'][:].data.astype(np.float64), ds['lat'][:].data.astype(np.float64)
        lonc, latc = ds['lonc'][:].data.astype(np.float64), ds['latc'][:].data.astype(np.float64)
        tri = ds['nv'][:].data.T - 1

    sel = np.arange(len(lonc))
    if subset_bbox is not None:
        lo0, lo1, la0, la1 = subset_bbox
        sel = np.flatnonzero((lonc >= lo0) & (lonc <= lo1) & (latc >= la0) & (latc <= la1))
        if not len(sel):
            raise ValueError(f'No model elements inside points.subset_bbox {subset_bbox}')

    nx, ny = Transformer.from_crs(LONLAT_CRS, crs, always_xy=True).transform(lon, lat)
    w = ELEMENT_SAMPLES[samples_per_element]           # (k, 3)
    x = (w @ nx[tri[sel]].T).T                         # (n_sel, k)
    y = (w @ ny[tri[sel]].T).T
    return {'n_ele': len(lonc), 'sel': sel, 'x': x.ravel(), 'y': y.ravel(), 'k': len(w)}


def north_rotation(lon, lat, from_crs, to_crs):
    """Clockwise angle (degrees) from from_crs's north to to_crs's grid north
    at each lon/lat, i.e. a wind direction measured in from_crs becomes
    direction + north_rotation(...) measured in to_crs.
    """
    lon, lat = np.asarray(lon, np.float64), np.asarray(lat, np.float64)
    to_lonlat = Transformer.from_crs(from_crs, LONLAT_CRS, always_xy=True)
    to_dst = Transformer.from_crs(LONLAT_CRS, to_crs, always_xy=True)
    fx, fy = Transformer.from_crs(LONLAT_CRS, from_crs, always_xy=True).transform(lon, lat)
    step = 1e-4 if CRS.from_user_input(from_crs).is_geographic else 10.0
    x0, y0 = to_dst.transform(*to_lonlat.transform(fx, fy))
    x1, y1 = to_dst.transform(*to_lonlat.transform(fx, fy + step))
    return np.degrees(np.arctan2(x1 - x0, y1 - y0))


def init_partial(path, n_points, dir_div, ws, speed_index, attrs=None):
    """Create one wind speed's partial netCDF file, deficit(point, dir) filled
    with NaN, for later assembly by run_assemble_partials.py. Each direction's
    slice is filled in as it's computed (see write_partial_direction()).

    If path already exists it's left untouched, so a rerun after a crash picks
    up the file as-is and resumes the directions that are still NaN (see
    get_pending_dir_indices()) - unless it was made with different attrs
    (e.g. a different turbine year), which raises rather than mixing the two.
    """
    path = Path(path)
    attrs = attrs or {}
    if path.exists():
        with nc.Dataset(path) as ds:
            existing = {k: ds.getncattr(k) for k in attrs if k in ds.ncattrs()}
            n_existing = len(ds.dimensions['point']) if 'point' in ds.dimensions else None
        if existing != attrs or n_existing != n_points:
            raise ValueError(f'{path} already exists but was made with {existing} ({n_existing} points), '
                             f'not {attrs} ({n_points} points) - move it aside or use a different '
                             'paths.partial_dir')
        return
    with nc.Dataset(path, 'w') as ds:
        ds.createDimension('point', n_points)
        ds.createDimension('dir', len(dir_div))
        ds.createVariable('dir', 'f8', ('dir',))[:] = dir_div
        ds.createVariable('deficit', 'f4', ('point', 'dir'), fill_value=False)[:] = np.nan
        ds.setncatts({'speed': float(ws), 'speed_index': int(speed_index), **attrs})


def get_pending_dir_indices(path):
    """Indices of the directions whose deficit in the partial file at path is
    still all-NaN, i.e. not yet computed (or lost to a crash mid-write).
    """
    with nc.Dataset(path) as ds:
        missing = np.isnan(ds['deficit'][:]).all(axis=0)
    return [int(i) for i in np.flatnonzero(missing)]


def write_partial_direction(path, dir_index, deficit):
    """Write one direction's deficit(point) into an already-initialised
    partial file, as soon as it's computed, so a crash only loses in-flight work.
    """
    with nc.Dataset(path, 'r+') as ds:
        ds['deficit'][:, dir_index] = deficit
        ds.sync()


def apply_grid_deficits(uwind, vwind, deficit_file, deficit_var='deficit', dir_offset=None, chunk_size=100):
    """Reduce FVCOM wind components by deficits already on the model grid.

    The deficit file holds deficit(nele, spd, dir) - wind speed as a fraction
    of freestream - on the same elements as the wind. For each time and
    element the nearest direction bin is used and the deficit is linearly
    interpolated between the two neighbouring speed bins (speeds outside the
    bins use the first/last bin). u and v are both scaled by the deficit, so
    the wind direction is unchanged. Missing deficits are treated as 1 (no
    wake effect).

    Direction follows PyWake's convention: the direction the wind blows
    *from*, clockwise from north (so westerly wind, u > 0, is 270). The
    deficit's directions are relative to the grid north of the CRS PyWake ran
    in, so the wind direction (relative to the model's own north) is rotated
    by dir_offset(nele) degrees before picking a bin - see north_rotation().
    If dir_offset is None the file's dir_offset variable is used, or no
    rotation if it has none (files made before it was added; those were
    computed in EPSG:32631, so pass north_rotation(lonc, latc, <model CRS>,
    'EPSG:32631') for them).

    Parameters
    ----------
    uwind, vwind : array-like, shape (n_time, nele)
        Wind components along the model's x/y (east/north) axes.
    deficit_file : str or Path
        netCDF file with deficit(nele, spd, dir) and spd/dir coordinates.
    dir_offset : array-like, shape (nele,), optional
        Rotation (degrees clockwise) from the model's north to the deficit's.
    chunk_size : int
        Number of time steps processed at once.

    Returns
    -------
    uwind_reduced, vwind_reduced : np.ndarray, shape (n_time, nele)
    """
    uwind = np.asarray(uwind)
    vwind = np.asarray(vwind)

    # Read the packed int16 deficits rather than unpacking the whole array to
    # float, and unpack only the values that are picked out. This holds the
    # whole deficit array (nele x spd x dir x 2 bytes: ~2 GB on the original
    # 50,719-element grid, ~6 GB on the 148,877-element one) - for big grids
    # or long wind files, run_apply_deficits.py works through it in blocks.
    with nc.Dataset(deficit_file) as ds:
        info = read_deficit_info(ds, deficit_var, dir_offset)
        deficit = info.pop('var')[:]

    if uwind.shape[-1] != deficit.shape[0]:
        raise ValueError(f'Wind has {uwind.shape[-1]} elements but the deficit file has {deficit.shape[0]}')

    uwind_reduced = np.empty(uwind.shape, dtype=float)
    vwind_reduced = np.empty(vwind.shape, dtype=float)
    for start in range(0, uwind.shape[0], chunk_size):
        t = slice(start, start + chunk_size)
        uwind_reduced[t], vwind_reduced[t] = reduce_winds(uwind[t], vwind[t], deficit, **info)
    return uwind_reduced, vwind_reduced


def read_deficit_info(ds, deficit_var='deficit', dir_offset=None):
    """From an open deficit netCDF, the bins, packing and dir_offset needed by
    reduce_winds(), plus 'var', the deficit variable set to return raw
    (packed) values - slice it to read the elements wanted.
    """
    spd_bins = ds['spd'][:].astype(float)
    dir_bins = ds['dir'][:].astype(float)
    if dir_offset is None:
        if 'dir_offset' in ds.variables:
            dir_offset = ds['dir_offset'][:].astype(float)
        else:
            print(f'Warning: {ds.filepath()} has no dir_offset variable - assuming its directions '
                  'are relative to the model grid north')
            dir_offset = 0.0
    var = ds[deficit_var]
    var.set_auto_maskandscale(False)

    dir_step = dir_bins[1] - dir_bins[0]
    if not np.allclose(np.diff(dir_bins), dir_step) or not np.isclose(len(dir_bins) * dir_step, 360):
        raise ValueError('Direction bins must be evenly spaced round the full circle')
    dir_offset = np.broadcast_to(np.asarray(dir_offset, dtype=float), (var.shape[0],))
    return {'var': var, 'spd_bins': spd_bins, 'dir_bins': dir_bins, 'dir_offset': dir_offset,
            'scale': getattr(var, 'scale_factor', 1.0), 'offset': getattr(var, 'add_offset', 0.0),
            'fill': getattr(var, '_FillValue', None)}


def reduce_winds(u, v, deficit, spd_bins, dir_bins, dir_offset, scale=1.0, offset=0.0, fill=None):
    """Scale wind components u, v (n_time, n) by the raw deficits
    deficit (n, spd, dir) for the same n elements - the nearest direction bin
    and linear interpolation between speed bins (see apply_grid_deficits()).
    dir_offset is per element (n,), or the whole grid's, sliced to match.
    """
    n_ele = deficit.shape[0]
    dir_offset = np.asarray(dir_offset, dtype=float)
    if dir_offset.shape[0] != n_ele:
        raise ValueError(f'dir_offset has {dir_offset.shape[0]} elements but deficit has {n_ele}')
    dir_step = dir_bins[1] - dir_bins[0]

    def unpack(raw):
        vals = raw * scale + offset
        if fill is not None:
            vals = np.where(raw == fill, 1.0, vals)
        return vals

    speed = np.hypot(u, v)
    wind_from = (np.degrees(np.arctan2(-u, -v)) + dir_offset) % 360
    dir_idx = np.rint((wind_from - dir_bins[0]) / dir_step).astype(int) % len(dir_bins)

    # Lower speed bin and linear weight towards the one above
    spd_idx = np.clip(np.searchsorted(spd_bins, speed, side='right') - 1, 0, len(spd_bins) - 2)
    weight = (speed - spd_bins[spd_idx]) / (spd_bins[spd_idx + 1] - spd_bins[spd_idx])
    weight = np.clip(weight, 0, 1)

    ele = np.arange(n_ele)
    d_lo = unpack(deficit[ele, spd_idx, dir_idx])
    d_hi = unpack(deficit[ele, spd_idx + 1, dir_idx])
    d = (1 - weight) * d_lo + weight * d_hi
    return u * d, v * d
