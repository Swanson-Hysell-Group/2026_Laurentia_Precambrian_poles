"""Map the site coordinates of the Piper (1995) contribution.

Piper (1995) gives no site coordinates, so the coordinates in ``../sites.txt`` were read from
Fig. 2 of the paper (see the docstring of ``build_piper1995.py``): the main map is
georeferenced from its 61.25 N and 48 W ticks and its 5 km scale bar, and sites in the four
inset maps are mapped through the boxes that outline the insets on the main map.

Usage: python plot_site_coordinates.py
Writes Piper1995_site_coordinates.png next to this script.

Optional: python plot_site_coordinates.py --paper <path to the Piper (1995) PDF>
also writes Piper1995_site_coordinates_on_Fig2.png, the coordinates plotted back onto the main
map of Fig. 2 (p. 341) as a check of the map reading. That image reproduces the published
figure, so it is not part of the repository.
"""
import argparse
import os
import subprocess
import tempfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SITES = os.path.join(HERE, '..', 'sites.txt')
# georeference of the main map of Fig. 2 at 400 dpi (as in build_piper1995.py)
X48W, Y6125, PX_PER_KM = 1851.5, 1309.0, 259.0 / 5.0
COLORS = {'BD1': '#1f77b4', 'BD2-BD3': '#d62728', 'Gronnedal': '#2ca02c', 'other': '#7f7f7f',
          'Mesozoic': '#9467bd'}


def load_sites():
    s = pd.read_csv(SITES, sep='\t', skiprows=1).drop_duplicates('site')
    # Piper (1995) sites only (the Piper & Stearn sites share one coordinate); Qaqortoq is off the map
    s = s[s['site'].str.startswith('P95-') & (s['site'] != 'P95-1')].copy()
    s['group'] = 'other'
    s.loc[s['description'].str.contains('BD1 '), 'group'] = 'BD1'
    s.loc[s['description'].str.contains('BD2-BD3'), 'group'] = 'BD2-BD3'
    s.loc[s['description'].str.contains('Gronnedal-Ika complex, included'), 'group'] = 'Gronnedal'
    s.loc[s['site'].str.startswith('P95-TD'), 'group'] = 'Mesozoic'
    return s


def to_pixels(lat, lon):
    y = Y6125 - (lat - 61.25) * 111.19 * PX_PER_KM
    x = X48W + ((lon - 360) + 48.0) * 111.32 * np.cos(np.radians(lat)) * PX_PER_KM
    return x, y


def plot_map(s, out):
    fig, ax = plt.subplots(figsize=(7, 7))
    for g, sub in s.groupby('group'):
        ax.scatter(sub['lon'], sub['lat'], s=22, color=COLORS[g], label=g, zorder=3)
    for _, r in s.iterrows():
        ax.annotate(r['site'].replace('P95-', ''), (r['lon'], r['lat']), fontsize=6,
                    xytext=(2, 2), textcoords='offset points')
    ax.set_xlabel('Longitude (deg E)')
    ax.set_ylabel('Latitude (deg N)')
    ax.set_aspect(1 / np.cos(np.radians(61.2)))
    ax.legend(fontsize=8, loc='lower right')
    ax.set_title('Piper (1995) site coordinates read from Fig. 2', fontsize=10)
    fig.savefig(out, dpi=200, bbox_inches='tight')
    print(f'-I- wrote {out}')


def overlay(s, pdf, out):
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run(['pdftoppm', '-r', '400', '-f', '3', '-l', '3', '-png', pdf,
                        os.path.join(tmp, 'p')], check=True)
        img = plt.imread([os.path.join(tmp, f) for f in os.listdir(tmp)][0])
    fig, ax = plt.subplots(figsize=(12, 10))
    ax.imshow(img, cmap='gray')
    x, y = to_pixels(s['lat'].values, s['lon'].values)
    ax.scatter(x, y, s=30, facecolors='none', edgecolors='red', linewidths=1.2)
    for xi, yi, name in zip(x, y, s['site']):
        ax.annotate(name.replace('P95-', ''), (xi, yi), color='red', fontsize=7, xytext=(3, 3),
                    textcoords='offset points')
    ax.set_xlim(450, 3300)
    ax.set_ylim(2750, 450)
    ax.axis('off')
    fig.savefig(out, dpi=150, bbox_inches='tight')
    print(f'-I- wrote {out}')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--paper', help='path to the Piper (1995) PDF, for the Fig. 2 overlay check')
    a = p.parse_args()
    sites = load_sites()
    plot_map(sites, os.path.join(HERE, 'Piper1995_site_coordinates.png'))
    if a.paper:
        overlay(sites, a.paper, os.path.join(HERE, 'Piper1995_site_coordinates_on_Fig2.png'))
