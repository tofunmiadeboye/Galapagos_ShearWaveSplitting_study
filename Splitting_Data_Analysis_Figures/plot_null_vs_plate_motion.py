#!/usr/bin/env python3
"""
plot_null_vs_plate_motion.py

Compares the back-azimuths of the null measurements with the absolute
plate-motion direction predicted by HS2-NUVEL1A (Gripp & Gordon, 2002:
the NUVEL-1A plate-motion model in the HS2 hotspot reference frame).

The predicted direction at each reference point is the compass bearing of
its velocity vector, atan2(Evel, Nvel). Each station is assigned to the
Cocos or Nazca plate from input/cocos_plate_stations.txt and compared with
the nearest reference point on that plate. Back-azimuths and plate-motion
directions are compared as axes (0-180 deg), so the angular difference
ranges from 0 (parallel) to 90 (perpendicular).

An event recorded as a null at several stations is counted once.

Inputs (in input/):
  splitting_results.xlsx                 splitting measurements
  midpoint_nazcaplate_hotspotframe.txt   HS2-NUVEL1A velocities, Nazca plate
  midpoint_cocosplate_hotspotframe.txt   HS2-NUVEL1A velocities, Cocos plate
  cocos_plate_stations.txt               stations on Cocos-plate crust

Outputs (in figures/):
  null_vs_plate_motion.png / .pdf

Run:
  python3 plot_null_vs_plate_motion.py
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MultipleLocator
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
INPUT = HERE / 'input'
XLS_FILE = INPUT / 'splitting_results.xlsx'
NAZCA_FILE = INPUT / 'midpoint_nazcaplate_hotspotframe.txt'
COCOS_FILE = INPUT / 'midpoint_cocosplate_hotspotframe.txt'
COCOS_STATIONS_FILE = INPUT / 'cocos_plate_stations.txt'
FIG_DIR = HERE / 'figures'
OUT_BASE = FIG_DIR / 'null_vs_plate_motion'

THRESHOLD_DEG = 20.0

C_NEAR = '#0072B2'
C_FAR = '#767676'
C_LINE = '#000000'
C_BAND = '#D55E00'

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
    'font.size': 12,
    'axes.titlesize': 14, 'axes.titleweight': 'bold',
    'axes.labelsize': 13, 'axes.labelweight': 'bold',
    'xtick.labelsize': 11, 'ytick.labelsize': 11,
    'legend.fontsize': 10.5, 'legend.frameon': False, 'savefig.dpi': 400,
})


def axial_difference(a, b):
    """Smallest angle between two directions treated as axes (0-180
    periodicity): 0 = parallel, 90 = perpendicular."""
    return np.abs(((a - b + 90) % 180) - 90)


def load_cocos_stations():
    lines = COCOS_STATIONS_FILE.read_text().splitlines()
    return {ln.strip() for ln in lines if ln.strip() and not ln.startswith('#')}


def load_plate_motion_points():
    def read_one(path, plate):
        df = pd.read_csv(path, sep=r'\s+', skiprows=1,
                         names=['lon', 'lat', 'Evel', 'Nvel', 'plate_ref', 'model', 'site'])
        df['plate'] = plate
        df['azimuth'] = np.degrees(np.arctan2(df['Evel'], df['Nvel'])) % 360
        return df
    return pd.concat([read_one(NAZCA_FILE, 'Nazca'), read_one(COCOS_FILE, 'Cocos')],
                     ignore_index=True)


def load_nulls():
    T = pd.read_excel(XLS_FILE)
    T.columns = [str(c).strip() for c in T.columns]
    Q = T['Manual'].astype(str).str.strip()
    null_rows = Q.isin(['Null', 'GoodNull', 'FairNull'])
    n_raw = int(null_rows.sum())

    evt_id = T['Date'].astype(str) + '_' + T['JulianDay'].astype(str)
    cols = ['Station', 'Station Lat', 'Station Lon', 'Backazimuth', 'Manual', 'Date', 'Phase']
    nul = T.loc[null_rows, cols].copy()
    nul['evtID'] = evt_id[null_rows]
    nul = nul.drop_duplicates(subset='evtID', keep='first').reset_index(drop=True)
    nul['event_date'] = pd.to_datetime(nul['Date'], errors='coerce').dt.strftime('%Y-%m-%d')
    nul['phase'] = nul['Phase'].fillna('?')
    return nul, n_raw


def main():
    nul, n_raw = load_nulls()
    pts = load_plate_motion_points()
    cocos_stations = load_cocos_stations()

    # nearest reference point on the station's plate
    pred, plate_used, dist_deg = [], [], []
    for _, r in nul.iterrows():
        plate = 'Cocos' if r['Station'] in cocos_stations else 'Nazca'
        sub = pts[pts['plate'] == plate]
        d2 = (sub['lon'] - r['Station Lon']) ** 2 + (sub['lat'] - r['Station Lat']) ** 2
        i = d2.idxmin()
        pred.append(sub.loc[i, 'azimuth'])
        plate_used.append(plate)
        dist_deg.append(np.sqrt(d2[i]))

    nul = nul.assign(pred_az=pred, plate=plate_used, match_dist_deg=dist_deg)
    nul['baz'] = nul['Backazimuth'] % 360
    nul['diff'] = axial_difference(nul['baz'], nul['pred_az'])
    nul = nul.sort_values('diff', ascending=True).reset_index(drop=True)
    labels = [f"{r.Station} · {r.event_date} · {r.phase}" for r in nul.itertuples()]

    # chance of falling within the threshold for a uniformly random axis
    n_close = int((nul['diff'] <= THRESHOLD_DEG).sum())
    p0 = (2 * THRESHOLD_DEG) / 180.0
    bt = binomtest(n_close, len(nul), p0, alternative='greater')

    print(f'Null measurements: {n_raw} rows -> {len(nul)} unique events.')
    print(nul[['Station', 'plate', 'event_date', 'phase', 'baz', 'pred_az', 'diff', 'match_dist_deg']]
          .round(2).to_string(index=False))
    print(f'\n{n_close} of {len(nul)} within +/-{THRESHOLD_DEG:.0f} deg of the HS2-NUVEL1A '
          f'prediction ({100*n_close/len(nul):.0f}%); chance={100*p0:.1f}%; '
          f'binomial p={bt.pvalue:.3f}')

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(13, 6.5))

    # (a) predicted against observed orientation
    pred_f, baz_f = nul['pred_az'] % 180, nul['baz'] % 180
    close = nul['diff'] <= THRESHOLD_DEG
    axA.scatter(pred_f[~close], baz_f[~close], color=C_FAR, s=110,
                edgecolor='black', linewidth=0.6, zorder=3, label=f'Δθ > {THRESHOLD_DEG:.0f}°')
    axA.scatter(pred_f[close], baz_f[close], color=C_NEAR, s=110,
                edgecolor='black', linewidth=0.6, zorder=4, label=f'Δθ ≤ {THRESHOLD_DEG:.0f}°')
    xx = np.array([0, 180])
    for off in (-180, 0, 180):
        axA.plot(xx, xx + off, color=C_LINE, lw=1.2, ls='--', zorder=1,
                 label='Equal orientations' if off == 0 else None)
    axA.set_xlim(0, 180)
    axA.set_ylim(0, 180)
    axA.xaxis.set_major_locator(MultipleLocator(30))
    axA.yaxis.set_major_locator(MultipleLocator(30))
    axA.set_aspect('equal')
    axA.set_xlabel('Predicted plate-motion azimuth, HS2-NUVEL1A (°)')
    axA.set_ylabel('Null back-azimuth orientation (°)')
    axA.set_title('(a)  Predicted vs. observed', loc='left', fontsize=17, fontweight='bold')
    axA.legend(loc='upper left', handlelength=1.3)
    axA.grid(True, ls=':', alpha=0.5)

    # (b) angular difference of each null, smallest first
    y = np.arange(len(nul))
    axB.axvspan(0, THRESHOLD_DEG, color=C_BAND, alpha=0.15, zorder=0,
                label=f'Within {THRESHOLD_DEG:.0f}°')
    colors = [C_NEAR if d <= THRESHOLD_DEG else C_FAR for d in nul['diff']]
    axB.scatter(nul['diff'], y, color=colors, s=110, edgecolor='black', linewidth=0.6, zorder=3)
    axB.set_yticks(y)
    axB.set_yticklabels(labels, fontsize=11)
    axB.set_xlim(0, 90)
    axB.xaxis.set_major_locator(MultipleLocator(10))
    axB.set_xlabel('Smallest angular difference, Δθ (°)')
    axB.set_title(f'(b)  {n_close} of {len(nul)} within {THRESHOLD_DEG:.0f}° (p={bt.pvalue:.2f})',
                  loc='left', fontsize=17, fontweight='bold')
    axB.grid(True, axis='x', ls=':', alpha=0.5)
    axB.legend(loc='lower right', handlelength=1.3)
    axB.invert_yaxis()

    fig.tight_layout()
    FIG_DIR.mkdir(exist_ok=True)
    fig.savefig(OUT_BASE.with_suffix('.png'), bbox_inches='tight')
    fig.savefig(OUT_BASE.with_suffix('.pdf'), bbox_inches='tight')
    print(f'\nSaved {OUT_BASE}.png / .pdf')


if __name__ == '__main__':
    main()
