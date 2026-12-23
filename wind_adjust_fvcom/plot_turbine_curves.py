#!/usr/bin/env python3
"""
QC plot of the turbine definitions used by run_make_deficits.py: the thrust
coefficient (Ct) and power curves of every turbine type in the fleet (for the
config's turbines.* settings and year), with the DTU 10MW / IEA 15MW / IEA
22MW reference turbines from definitions/ overlaid for comparison.

Usage
-----
python plot_turbine_curves.py --config config.yaml
python plot_turbine_curves.py --config config.yaml --year 2030 --out turbine_curves_2030.png
"""
import argparse
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

import utils
from run_make_deficits import build_reference_fleet, build_turbine_fleet

DPI = 150
WS = np.arange(0, 30.01, 0.1)
REFERENCE_CAPACITY_MW = [10, 15, 22]  # build_reference_fleet() order
INK = '#2b2b2b'


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yaml', help='Path to config YAML file')
    parser.add_argument('--year', type=int, default=None,
                        help='Only include turbines built in or before this year (default: turbines.year)')
    parser.add_argument('--out', default='turbine_curves.png', help='Output PNG')
    return parser.parse_args()


def main():
    args = parse_args()
    cfg = utils.load_config(args.config)
    tcfg = utils.get_turbine_config(cfg, args.year)
    turbines = utils.load_turbines(cfg['paths']['turbine_locations'], tcfg)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        wts, type_indices = build_turbine_fleet(turbines, tcfg, cfg['paths']['definitions_dir'])
        refs = build_reference_fleet(cfg['paths']['definitions_dir'])
    n_types = int(type_indices.max()) + 1
    counts = np.bincount(type_indices, minlength=n_types)

    diameters = np.array([wts.diameter(i) for i in range(n_types)])
    # Sequential single-hue scale for rotor diameter, trimmed so the smallest
    # rotors stay visible against the white background.
    cmap = plt.get_cmap('Blues')
    norm = matplotlib.colors.Normalize(diameters.min(), diameters.max())
    colour = lambda d: cmap(0.3 + 0.7 * norm(d))

    fig, (ax_ct, ax_p) = plt.subplots(1, 2, figsize=(14, 5.5), constrained_layout=True)
    for i in np.argsort(diameters):
        ax_ct.plot(WS, wts.ct(WS, type=i), color=colour(diameters[i]), lw=1.2)
        ax_p.plot(WS, wts.power(WS, type=i) / 1e6, color=colour(diameters[i]), lw=1.2)

    for i, cap in enumerate(REFERENCE_CAPACITY_MW):
        name = refs.name(i)
        ax_ct.plot(WS, refs.ct(WS, type=i), color=INK, lw=1.5, ls='--')
        ax_p.plot(WS, refs.power(WS, type=i) / 1e6, color=INK, lw=1.5, ls='--')
        ax_p.annotate(name, xy=(29.5, cap), xytext=(0, 3), textcoords='offset points',
                      ha='right', va='bottom', fontsize=8, color=INK)

    ax_ct.set_ylabel('Thrust coefficient Ct [-]')
    ax_p.set_ylabel('Power [MW]')
    for ax in (ax_ct, ax_p):
        ax.set_xlabel('Wind speed [m/s]')
        ax.set_xlim(0, 30)
        ax.set_ylim(bottom=0)
        ax.grid(color='#e5e5e5', lw=0.6)
        ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    ax_ct.set_ylim(0, 1.0)
    ax_ct.plot([], [], color=INK, lw=1.5, ls='--', label='Reference turbines (definitions/)')
    ax_ct.legend(loc='upper right', frameon=False, fontsize=9)

    year = 'all years' if tcfg['year'] is None else f'built by {tcfg["year"]}'
    fig.suptitle(f'{n_types} {tcfg["definition"]} turbine types ({len(turbines)} turbines, {year})')
    sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=matplotlib.colors.ListedColormap(
        [colour(d) for d in np.linspace(diameters.min(), diameters.max(), 256)]))
    fig.colorbar(sm, ax=[ax_ct, ax_p], shrink=0.85, label='Rotor diameter [m]')

    fig.savefig(args.out, dpi=DPI)
    print(f'Wrote {args.out}')
    for i in np.argsort(diameters):
        print(f'  {wts.name(i):14s} hub {wts.hub_height(i):6.1f} m  {counts[i]:5d} turbines')


if __name__ == '__main__':
    main()
