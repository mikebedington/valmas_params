#!/usr/bin/env python3
"""
QC (and presentation) plots of deficit(nele, spd, dir) files from
run_assemble_partials.py, on the FVCOM grid in paths.model_grid_file.

Plots, per scenario (a deficit file and the turbine year it was made for):
  qc_<name>_<spd>ms.png   - reduction for 8 directions at each of --speeds,
                            zoomed on the turbines
  qc_<name>_mesh_zoom.png - the mesh over the densest cluster of turbines
and across all scenarios:
  qc_summary_spd_dir.png  - max reduction / area affected for every bin
  qc_summary_vs_speed.png - the same against speed
  presentation_deficit_map.png - coastline, mesh, turbines and wakes (needs cartopy)

Deficits are plotted as the wind speed reduction, 100 * (1 - deficit) %.
Directions are the deficit file's (PyWake: the direction the wind blows
*from*, clockwise from its CRS's grid north). Speeds not yet written to a
file (spd_done == 0) are skipped.

Usage
-----
python plot_deficits.py --config config.yaml
python plot_deficits.py --config config.yaml \
    --scenario present_2025 present_deficit.nc 2025 \
    --scenario future_2050 future_deficit.nc 2050 --out-dir plots/
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import netCDF4 as nc
import numpy as np
from matplotlib.colors import PowerNorm

import utils

QC_DIRS = [0, 45, 90, 135, 180, 225, 270, 315]    # deg, wind from
AFFECTED = 1.0                                    # % reduction counted as "in a wake"
SHOW_MIN = 0.1                                    # % reduction below which nothing is drawn
VMAX = 25.0                                       # % colour scale max
NORM = PowerNorm(gamma=0.5, vmin=0, vmax=VMAX)    # stretch the weak far wake
TICKS = [0, 1, 2, 5, 10, 15, 20, 25]
CMAP = 'Purples'
LAND = '#d4d4d4'
TURBINE = '#e6550d'


def load_grid(grid_file):
    with nc.Dataset(grid_file) as ds:
        lon, lat = ds['lon'][:].data, ds['lat'][:].data
        tri = ds['nv'][:].data.T - 1
    return lon, lat, tri


def load_scenario(fname, year, tcfg, locations_csv):
    ds = nc.Dataset(fname)
    turb = utils.load_turbines(locations_csv, {**tcfg, 'year': year})
    return {'ds': ds, 'spd': ds['spd'][:].data, 'dir': ds['dir'][:].data,
            'done': ds['spd_done'][:].astype(bool), 'turb': turb}


def reduction(sc, spd, wdir):
    """% wind speed reduction on the elements, or None if this speed isn't written yet."""
    i = int(np.argmin(np.abs(sc['spd'] - spd)))
    j = int(np.argmin(np.abs((sc['dir'] - wdir + 180) % 360 - 180)))
    if not sc['done'][i]:
        return None
    d = sc['ds']['deficit'][:, i, j].filled(1.0)
    return 100 * (1 - d)


def wind_arrow(ax, wdir, xy=(0.1, 0.88), length=0.08, **kw):
    """Arrow in axes coords showing where the wind blows to."""
    th = np.radians(wdir)
    dx, dy = -np.sin(th) * length, -np.cos(th) * length
    ax.annotate('', xy=(xy[0] + dx / 2, xy[1] + dy / 2), xytext=(xy[0] - dx / 2, xy[1] - dy / 2),
                xycoords='axes fraction', arrowprops=dict(arrowstyle='-|>', color='k', lw=1.5), **kw)


def zoom_box(turb, lon, lat, pad=0.75):
    x0, x1 = turb.Longitude.min() - pad, turb.Longitude.max() + pad
    y0, y1 = turb.Latitude.min() - pad, turb.Latitude.max() + pad
    return max(x0, lon.min()), min(x1, lon.max()), max(y0, lat.min()), min(y1, lat.max())


def qc_maps(grid, sc, name, speeds, outdir):
    """One figure per speed: reduction for each direction, zoomed on the turbines."""
    lon, lat, tri = grid
    x0, x1, y0, y1 = zoom_box(sc['turb'], lon, lat)
    lonc, latc = lon[tri].mean(1), lat[tri].mean(1)
    inbox = (lonc > x0 - 0.5) & (lonc < x1 + 0.5) & (latc > y0 - 0.5) & (latc < y1 + 0.5)
    tri_box = mtri.Triangulation(lon, lat, tri[inbox])
    coslat = np.cos(np.radians((y0 + y1) / 2))
    aspect = (y1 - y0) / ((x1 - x0) * coslat)

    for spd in speeds:
        panels = [(wdir, reduction(sc, spd, wdir)) for wdir in QC_DIRS]
        if any(r is None for _, r in panels):
            print(f'  {name}: {spd} m/s not in file yet, skipped')
            continue
        fig, axs = plt.subplots(2, 4, figsize=(16, 8 * aspect + 1.5), sharex=True, sharey=True,
                                constrained_layout=True)
        for ax, (wdir, r) in zip(axs.flat, panels):
            ax.set_facecolor(LAND)
            pc = ax.tripcolor(tri_box, facecolors=r[inbox], cmap=CMAP, norm=NORM)
            ax.plot(sc['turb'].Longitude, sc['turb'].Latitude, ',', color=TURBINE, alpha=0.6)
            ax.set_xlim(x0, x1)
            ax.set_ylim(y0, y1)
            ax.set_aspect(1 / coslat)
            wind_arrow(ax, wdir)
            ax.set_title(f'from {wdir}°   max {r.max():.1f}%   '
                         f'{(r > AFFECTED).sum()} el. >{AFFECTED:g}%', fontsize=9)
        fig.colorbar(pc, ax=axs, shrink=0.8, label='Wind speed reduction (%)', ticks=TICKS, extend='max')
        fig.supxlabel('Longitude (°E)')
        fig.supylabel('Latitude (°N)')
        fig.suptitle(f'{name}: {spd:g} m/s freestream  (orange = turbines, arrow = wind blowing towards)')
        f = outdir / f'qc_{name}_{spd:05.2f}ms.png'
        fig.savefig(f, dpi=150)
        plt.close(fig)
        print(f'  wrote {f}')


def qc_mesh_zoom(grid, sc, name, outdir, spd=10, wdir=270, half=0.6):
    """Close-up on the densest cluster with the mesh drawn, to check the wake is resolved."""
    lon, lat, tri = grid
    r = reduction(sc, spd, wdir)
    if r is None:
        return
    t = sc['turb']
    h, xe, ye = np.histogram2d(t.Longitude, t.Latitude, bins=[np.arange(-15, 15, 0.5), np.arange(45, 65, 0.5)])
    i, j = np.unravel_index(h.argmax(), h.shape)
    cx, cy = xe[i] + 0.25, ye[j] + 0.25
    x0, x1 = cx - 2 * half, cx + 2 * half
    y0, y1 = cy - half, cy + half
    lonc, latc = lon[tri].mean(1), lat[tri].mean(1)
    inbox = (lonc > x0 - 0.2) & (lonc < x1 + 0.2) & (latc > y0 - 0.2) & (latc < y1 + 0.2)
    tri_box = mtri.Triangulation(lon, lat, tri[inbox])

    fig, ax = plt.subplots(figsize=(10, 4.6), constrained_layout=True)
    ax.set_facecolor(LAND)
    pc = ax.tripcolor(tri_box, facecolors=r[inbox], cmap=CMAP, norm=NORM)
    ax.triplot(tri_box, color='#404040', lw=0.25)
    ax.plot(t.Longitude, t.Latitude, '.', color=TURBINE, ms=3)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(1 / np.cos(np.radians(cy)))
    wind_arrow(ax, wdir, xy=(0.06, 0.9), length=0.06)
    fig.colorbar(pc, ax=ax, label='Wind speed reduction (%)', ticks=TICKS, extend='max')
    ax.set_title(f'{name}: mesh resolution at the densest cluster, {spd} m/s from {wdir}°')
    ax.set_xlabel('Longitude (°E)')
    ax.set_ylabel('Latitude (°N)')
    f = outdir / f'qc_{name}_mesh_zoom.png'
    fig.savefig(f, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'  wrote {f}')


def summarise(sc):
    """Max reduction and number of affected elements for every speed/direction bin."""
    ns, nd = len(sc['spd']), len(sc['dir'])
    rmax = np.full((ns, nd), np.nan)
    naff = np.full((ns, nd), np.nan)
    for i in np.flatnonzero(sc['done']):
        r = 100 * (1 - sc['ds']['deficit'][:, i, :].filled(1.0))
        rmax[i] = r.max(0)
        naff[i] = (r > AFFECTED).sum(0)
    return rmax, naff


def qc_summary(scens, outdir):
    """Heatmaps over all speed/direction bins plus the direction-averaged curves vs speed.

    Expect: nothing below cut-in, a peak around/below rated speed, a fall as the
    thrust coefficient drops, and nothing above cut-out. Direction dependence should
    be smooth, with peaks where farms line up along the wind - a single speed or
    direction that stands out is likely a failed computation.
    """
    stats = {n: summarise(sc) for n, sc in scens.items()}
    stats = {n: s for n, s in stats.items() if np.isfinite(s[0]).any()}
    if not stats:
        return
    fig, axs = plt.subplots(len(stats), 2, figsize=(14, 4.5 * len(stats)), squeeze=False,
                            constrained_layout=True)
    for row, (n, (rmax, naff)) in zip(axs, stats.items()):
        sc = scens[n]
        hd, hs = np.diff(sc['dir'][:2]).item() / 2 if len(sc['dir']) > 1 else 1, \
            np.diff(sc['spd'][:2]).item() / 2 if len(sc['spd']) > 1 else 0.5
        ext = [sc['dir'][0] - hd, sc['dir'][-1] + hd, sc['spd'][0] - hs, sc['spd'][-1] + hs]
        im = row[0].imshow(rmax, origin='lower', aspect='auto', extent=ext, cmap=CMAP, vmin=0)
        fig.colorbar(im, ax=row[0], label='Max reduction (%)')
        im = row[1].imshow(naff, origin='lower', aspect='auto', extent=ext, cmap=CMAP, vmin=0)
        fig.colorbar(im, ax=row[1], label=f'Elements with >{AFFECTED:g}% reduction')
        for ax in row:
            ax.set_xlabel('Wind from (°)')
            ax.set_ylabel('Freestream speed (m/s)')
            ax.set_xticks(range(0, 361, 45))
            ax.set_title(n)
    f = outdir / 'qc_summary_spd_dir.png'
    fig.savefig(f, dpi=150)
    plt.close(fig)
    print(f'  wrote {f}')

    fig, axs = plt.subplots(1, 2, figsize=(12, 4), constrained_layout=True)
    for n, (rmax, naff) in stats.items():
        spd = scens[n]['spd']
        axs[0].plot(spd, np.nanmax(rmax, 1), lw=2, label=n)
        axs[1].plot(spd, np.nanmean(naff, 1), lw=2, label=n)
    axs[0].set_ylabel('Max reduction over all directions (%)')
    axs[1].set_ylabel(f'Mean no. elements >{AFFECTED:g}% reduction')
    for ax in axs:
        ax.set_xlabel('Freestream speed (m/s)')
        ax.grid(alpha=0.3)
        ax.legend(frameon=False)
    f = outdir / 'qc_summary_vs_speed.png'
    fig.savefig(f, dpi=150)
    plt.close(fig)
    print(f'  wrote {f}')


def presentation(grid, scens, outdir, spd, wdir):
    """Context map: coastline, model mesh, turbines and wake at a typical wind."""
    try:
        import cartopy.crs as ccrs
        import cartopy.feature as cfeature
    except ImportError:
        print('  cartopy not installed - skipping the presentation map')
        return
    lon, lat, tri = grid
    panels = [(n, sc, reduction(sc, spd, wdir)) for n, sc in scens.items()]
    panels = [p for p in panels if p[2] is not None]
    if not panels:
        return
    proj = ccrs.LambertConformal(central_longitude=float(np.mean(lon)), central_latitude=float(np.mean(lat)),
                                 standard_parallels=(np.percentile(lat, 25), np.percentile(lat, 75)))
    pc_crs = ccrs.PlateCarree()
    land = cfeature.NaturalEarthFeature('physical', 'land', '10m', facecolor=LAND, edgecolor='none')
    coast = cfeature.NaturalEarthFeature('physical', 'coastline', '10m', facecolor='none',
                                         edgecolor='#555555', linewidth=0.5)
    triang = mtri.Triangulation(lon, lat, tri)

    fig, axs = plt.subplots(1, len(panels), figsize=(8 * len(panels) + 1.2, 7.6),
                            subplot_kw={'projection': proj}, squeeze=False, constrained_layout=True)
    for ax, (n, sc, r) in zip(axs[0], panels):
        ax.set_extent([lon.min() - 0.3, lon.max() + 0.3, lat.min() - 0.2, lat.max() + 0.2], crs=pc_crs)
        ax.set_facecolor('#eef3f7')
        ax.add_feature(land, zorder=1)
        ax.triplot(triang, color='#8c8c8c', lw=0.08, transform=pc_crs, zorder=2)
        show = r > SHOW_MIN
        pc = ax.tripcolor(mtri.Triangulation(lon, lat, tri[show]), facecolors=r[show],
                          cmap=CMAP, norm=NORM, transform=pc_crs, zorder=3)
        ax.add_feature(coast, zorder=4)
        ax.scatter(sc['turb'].Longitude, sc['turb'].Latitude, s=0.3, c=TURBINE, lw=0,
                   transform=pc_crs, zorder=5)
        gl = ax.gridlines(draw_labels=True, x_inline=False, y_inline=False, rotate_labels=False,
                          lw=0.3, color='#999999', alpha=0.5)
        gl.top_labels = gl.right_labels = False
        wind_arrow(ax, wdir, xy=(0.08, 0.9), length=0.07, zorder=6)
        ax.text(0.08, 0.83, f'{spd:g} m/s', transform=ax.transAxes, ha='center', fontsize=10, zorder=6)
        ax.set_title(f'{n.replace("_", " ").capitalize()}: {len(sc["turb"]):,} turbines', fontsize=13)
    fig.colorbar(pc, ax=axs[0], shrink=0.7, label='Wind speed reduction (%)', ticks=TICKS, extend='max')
    fig.suptitle(f'Offshore wind farm wakes on the FVCOM mesh — {spd:g} m/s wind from {wdir:g}°', fontsize=14)
    f = outdir / 'presentation_deficit_map.png'
    fig.savefig(f, dpi=250)
    plt.close(fig)
    print(f'  wrote {f}')


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yaml', help='Path to config YAML file')
    parser.add_argument('--scenario', nargs=3, action='append', metavar=('NAME', 'FILE', 'YEAR'),
                        help='A deficit file and the turbine year it was made for ("all" for every '
                             'turbine); repeat to plot several. Default: paths.grid_output_file with '
                             'turbines.year from the config.')
    parser.add_argument('--speeds', type=float, nargs='+', default=[4, 8, 11, 15, 25],
                        help='Speeds (m/s) for the per-direction QC maps')
    parser.add_argument('--present-speed', type=float, default=10, help='Speed for the presentation map')
    parser.add_argument('--present-dir', type=float, default=225, help='Direction for the presentation map')
    parser.add_argument('--skip-summary', action='store_true', help='Skip the (slower) all-bin summary')
    parser.add_argument('--out-dir', default='plots')
    return parser.parse_args()


def main():
    args = parse_args()
    cfg = utils.load_config(args.config)
    tcfg = utils.get_turbine_config(cfg)
    outdir = Path(args.out_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    if args.scenario:
        scen_args = [(n, f, None if y == 'all' else int(y)) for n, f, y in args.scenario]
    else:
        scen_args = [('deficit', cfg['paths']['grid_output_file'], tcfg['year'])]

    grid = load_grid(cfg['paths']['model_grid_file'])
    scens = {n: load_scenario(f, y, tcfg, cfg['paths']['turbine_locations']) for n, f, y in scen_args}
    for n, sc in scens.items():
        print(f'{n}: {sc["done"].sum()}/{len(sc["done"])} speeds written, {len(sc["turb"])} turbines')
        qc_maps(grid, sc, n, args.speeds, outdir)
        qc_mesh_zoom(grid, sc, n, outdir)
    if not args.skip_summary:
        qc_summary(scens, outdir)
    presentation(grid, scens, outdir, args.present_speed, args.present_dir)


if __name__ == '__main__':
    main()
