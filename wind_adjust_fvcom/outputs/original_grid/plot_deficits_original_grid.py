# QC and presentation plots of the wind deficits interpolated onto the FVCOM grid
#
#   python plot_deficits.py                 # all plots
#   python plot_deficits.py --skip-summary  # skip the (slower) all-speed summary
#
# Deficits are plotted as the wind speed reduction, 100 * (1 - deficit) %.
# Directions follow PyWake: the direction the wind blows *from*, clockwise
# from north. Speeds not yet written to a file (spd_done == 0) are skipped.
import argparse
from pathlib import Path

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import netCDF4 as nc
import numpy as np
import pandas as pd
from matplotlib.colors import PowerNorm

GRID_FILE = 'restart_grid.nc'
TURBINE_FILE = 'turbine_locations.csv'
SCENARIOS = {  # name: (deficit file, last construction year included)
    'present_2025': ('present_deficit_masked.nc', 2025),
    'future_2050': ('future_deficit_masked.nc', 2050),
}


QC_SPEEDS = [4, 8, 11, 15, 25]                    # m/s
QC_DIRS = [0, 45, 90, 135, 180, 225, 270, 315]    # deg, wind from
PRES_SPEED, PRES_DIR = 10, 225                    # prevailing south-westerly
AFFECTED = 1.0                                    # % reduction counted as "in a wake"
SHOW_MIN = 0.1                                    # % reduction below which nothing is drawn
VMAX = 25.0                                       # % colour scale max
NORM = PowerNorm(gamma=0.5, vmin=0, vmax=VMAX)    # stretch the weak far wake
CMAP = 'Purples'
LAND, SEA = '#d4d4d4', '#ffffff'


def load_grid():
    with nc.Dataset(GRID_FILE) as ds:
        lon, lat = ds['lon'][:].data, ds['lat'][:].data
        tri = ds['nv'][:].data.T - 1
    return lon, lat, tri


def load_scenario(fname, year):
    ds = nc.Dataset(fname)
    turb = pd.read_csv(TURBINE_FILE)
    turb = turb[turb.Year <= year]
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


def qc_maps(grid, sc, name, outdir):
    """One figure per speed: reduction for each direction, zoomed on the turbines."""
    lon, lat, tri = grid
    x0, x1, y0, y1 = zoom_box(sc['turb'], lon, lat)
    lonc, latc = lon[tri].mean(1), lat[tri].mean(1)
    inbox = (lonc > x0 - 0.5) & (lonc < x1 + 0.5) & (latc > y0 - 0.5) & (latc < y1 + 0.5)
    tri_box = mtri.Triangulation(lon, lat, tri[inbox])
    aspect = (y1 - y0) / ((x1 - x0) * np.cos(np.radians((y0 + y1) / 2)))

    for spd in QC_SPEEDS:
        fig, axs = plt.subplots(2, 4, figsize=(16, 8 * aspect + 1.5),
                                sharex=True, sharey=True, constrained_layout=True)
        written = True
        for ax, wdir in zip(axs.flat, QC_DIRS):
            r = reduction(sc, spd, wdir)
            ax.set_facecolor(LAND)
            if r is None:
                written = False
                break
            pc = ax.tripcolor(tri_box, facecolors=r[inbox], cmap=CMAP, norm=NORM)
            ax.plot(sc['turb'].Longitude, sc['turb'].Latitude, ',', color='#e6550d', alpha=0.6)
            ax.set_xlim(x0, x1)
            ax.set_ylim(y0, y1)
            ax.set_aspect(1 / np.cos(np.radians((y0 + y1) / 2)))
            wind_arrow(ax, wdir)
            ax.set_title(f'from {wdir}°   max {r.max():.1f}%   '
                         f'{(r > AFFECTED).sum()} el. >{AFFECTED:g}%', fontsize=9)
        if not written:
            plt.close(fig)
            print(f'  {name}: {spd} m/s not in file yet, skipped')
            continue
        fig.colorbar(pc, ax=axs, shrink=0.8, label='Wind speed reduction (%)',
                     ticks=[0, 1, 2, 5, 10, 15, 20, 25])
        fig.suptitle(f'{name}: {spd} m/s freestream  (orange = turbines, arrow = wind blowing towards)')
        f = outdir / f'qc_{name}_{spd:02d}ms.png'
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
    h, xe, ye = np.histogram2d(t.Longitude, t.Latitude, bins=[np.arange(-5, 9, 0.5), np.arange(51, 62, 0.5)])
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
    ax.plot(t.Longitude, t.Latitude, '.', color='#e6550d', ms=3)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect(1 / np.cos(np.radians(cy)))
    wind_arrow(ax, wdir, xy=(0.06, 0.9), length=0.06)
    fig.colorbar(pc, ax=ax, label='Wind speed reduction (%)', ticks=[0, 1, 2, 5, 10, 15, 20, 25])
    ax.set_title(f'{name}: mesh resolution at the densest cluster, {spd} m/s from {wdir}°')
    f = outdir / f'qc_{name}_mesh_zoom.png'
    fig.savefig(f, dpi=150)
    plt.close(fig)
    print(f'  wrote {f}')


def summarise(sc):
    """Max reduction and number of affected elements for every speed/direction bin."""
    ns, nd = len(sc['spd']), len(sc['dir'])
    rmax = np.full((ns, nd), np.nan)
    naff = np.full((ns, nd), np.nan)
    for i in np.where(sc['done'])[0]:
        r = 100 * (1 - sc['ds']['deficit'][:, i, :].filled(1.0))
        rmax[i] = r.max(0)
        naff[i] = (r > AFFECTED).sum(0)
    return rmax, naff


def qc_summary(scens, outdir):
    """Heatmaps over all speed/direction bins plus the direction-averaged curves vs speed.

    Expect: nothing below cut-in, a peak around/below rated speed, a fall as the
    thrust coefficient drops, and nothing above cut-out. Direction dependence should
    be smooth, with peaks where farms line up along the wind.
    """
    stats = {n: summarise(sc) for n, sc in scens.items()}
    stats = {n: s for n, s in stats.items() if np.isfinite(s[0]).any()}
    if not stats:
        return
    fig, axs = plt.subplots(len(stats), 2, figsize=(14, 4.5 * len(stats)), squeeze=False,
                            constrained_layout=True)
    for row, (n, (rmax, naff)) in zip(axs, stats.items()):
        sc = scens[n]
        ext = [sc['dir'][0] - 1, sc['dir'][-1] + 1, sc['spd'][0] - 0.125, sc['spd'][-1] + 0.125]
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


def presentation(grid, scens, outdir):
    """European context map: coastline, model mesh, turbines and wake at a typical wind."""
    lon, lat, tri = grid
    panels = [(n, sc, reduction(sc, PRES_SPEED, PRES_DIR)) for n, sc in scens.items()]
    panels = [p for p in panels if p[2] is not None]
    if not panels:
        return
    proj = ccrs.LambertConformal(central_longitude=0, central_latitude=54, standard_parallels=(50, 58))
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
        ax.scatter(sc['turb'].Longitude, sc['turb'].Latitude, s=0.3, c='#e6550d', lw=0,
                   transform=pc_crs, zorder=5)
        gl = ax.gridlines(draw_labels=True, x_inline=False, y_inline=False, rotate_labels=False, lw=0.3, color='#999999', alpha=0.5)
        gl.top_labels = gl.right_labels = False
        wind_arrow(ax, PRES_DIR, xy=(0.08, 0.9), length=0.07, zorder=6)
        ax.text(0.08, 0.83, f'{PRES_SPEED} m/s', transform=ax.transAxes, ha='center', fontsize=10, zorder=6)
        label = n.replace('_', ' ').capitalize()
        ax.set_title(f'{label}: {len(sc["turb"]):,} turbines', fontsize=13)
    fig.colorbar(pc, ax=axs[0], shrink=0.7, label='Wind speed reduction (%)', ticks=[0, 1, 2, 5, 10, 15, 20, 25])
    fig.suptitle(f'Offshore wind farm wakes on the FVCOM mesh — {PRES_SPEED} m/s wind from {PRES_DIR}°',
                 fontsize=14)
    f = outdir / 'presentation_deficit_map.png'
    fig.savefig(f, dpi=250)
    plt.close(fig)
    print(f'  wrote {f}')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--outdir', default='plots')
    p.add_argument('--skip-summary', action='store_true')
    args = p.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(exist_ok=True)

    grid = load_grid()
    scens = {n: load_scenario(f, y) for n, (f, y) in SCENARIOS.items() if Path(f).exists()}
    for n, sc in scens.items():
        print(f'{n}: {sc["done"].sum()}/{len(sc["done"])} speeds written, {len(sc["turb"])} turbines')
        qc_maps(grid, sc, n, outdir)
        qc_mesh_zoom(grid, sc, n, outdir)
    if not args.skip_summary:
        qc_summary(scens, outdir)
    presentation(grid, scens, outdir)


if __name__ == '__main__':
    main()
