#!/usr/bin/env python3
"""
step2_make_rose_data.py

Precompute the geometry and circular statistics for the 2x2 rose-diagram
figure drawn by step4_plot_rose_diagrams.sh. Reads the per-event angle files
written by step1_export_event_data.m:

  data/baz_all.txt         back-azimuths of all candidate events
  data/baz_splits.txt      back-azimuths of events with a split
  data/baz_nulls.txt       back-azimuths of events with a null
  data/fastdir_splits.txt  fast directions of the split events (0-180)

All angles are compass bearings (0 = N, clockwise). The radial unit is
percent of n in that panel (not raw counts), so panels with very different
sample sizes remain comparable on one shared radial scale.

Outputs, into data/rose/:
  {panel}_wedges.txt   histogram wedge polygons (percent-of-n radial units)
  {panel}_meta.txt     n, tab, "OK" or "EMPTY"
  grid_rings.txt       concentric percent rings, shared by all panels
  grid_spokes.txt      30-degree angular reference lines
  cardinal_labels.txt  N/E/S/W label positions
  shared_Rmax.txt      padded and unpadded radial maximum (percent)
  stats_summary.txt    n, mean direction, 95% CI and Rayleigh p per panel
"""
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(DATA, "rose")
os.makedirs(OUT, exist_ok=True)

BIN_WIDTH = 10           # degrees, identical in every panel
RING_FRACS = (0.5, 1.0)  # two rings: half and full of the shared max
SPOKE_STEP = 30          # degrees
N_BOOT = 3000
random.seed(20250831)    # reproducible bootstrap


def load_angles(path):
    vals = []
    with open(path) as f:
        for line in f:
            p = line.split()
            if p:
                vals.append(float(p[0]) % 360)
    return vals


def circ_stats(angles, axial):
    """Rayleigh test and bootstrap 95% CI on the circular mean direction.
    axial=True uses the angle-doubling method for undirected (0-180) data."""
    n = len(angles)
    if n == 0:
        return dict(n=0)
    mod = 180.0 if axial else 360.0

    def mean_dir_of(sample):
        d = [(2*a) % 360 if axial else a for a in sample]
        rad = [math.radians(x) for x in d]
        C = sum(math.cos(r) for r in rad) / len(rad)
        S = sum(math.sin(r) for r in rad) / len(rad)
        R = math.sqrt(C*C + S*S)
        md = math.degrees(math.atan2(S, C)) % 360
        return (md/2.0) % mod if axial else md, R

    mean_dir, R = mean_dir_of(angles)
    z = n * R * R
    p_rayleigh = math.exp(-z) if z < 50 else 0.0
    boot = []
    for _ in range(N_BOOT):
        sample = [angles[random.randrange(n)] for _ in range(n)]
        md, _ = mean_dir_of(sample)
        boot.append((md - mean_dir + mod/2) % mod - mod/2)
    boot.sort()
    lo = boot[int(0.025*N_BOOT)]
    hi = boot[int(0.975*N_BOOT)]
    return dict(n=n, R=R, mean_dir=mean_dir, p=p_rayleigh, ci_lo=lo, ci_hi=hi)


def bin_percent(angles, n_norm):
    """Histogram in BIN_WIDTH-degree bins, as percent of n_norm."""
    edges = list(range(0, 361, BIN_WIDTH))
    counts = [0]*(len(edges)-1)
    for a in angles:
        i = min(int(a // BIN_WIDTH), len(counts)-1)
        counts[i] += 1
    return [(edges[i], edges[i+1], 100.0*counts[i]/n_norm) for i in range(len(counts))]


def compass_xy(az_deg, r):
    t = math.radians(az_deg)
    return r*math.sin(t), r*math.cos(t)


def write_wedges(path, bins):
    with open(path, "w") as f:
        for az0, az1, pct in bins:
            if pct <= 0:
                continue
            f.write(">\n0 0\n")
            steps = max(2, int((az1-az0)/2))
            for i in range(steps+1):
                az = az0 + (az1-az0)*i/steps
                x, y = compass_xy(az, pct)
                f.write(f"{x:.5f} {y:.5f}\n")
            f.write("0 0\n")


def write_rings(path, rmax):
    with open(path, "w") as f:
        for frac in RING_FRACS:
            r = rmax*frac
            f.write(">\n")
            for az in range(0, 361, 3):
                x, y = compass_xy(az, r)
                f.write(f"{x:.5f} {y:.5f}\n")


def write_spokes(path, rmax):
    with open(path, "w") as f:
        for az in range(0, 360, SPOKE_STEP):
            x, y = compass_xy(az, rmax)
            f.write(f">\n0 0\n{x:.5f} {y:.5f}\n")


def write_cardinal(path, rmax):
    labels = [(0, "N"), (90, "E"), (180, "S"), (270, "W")]
    with open(path, "w") as f:
        for az, lab in labels:
            x, y = compass_xy(az, rmax*1.14)
            f.write(f"{x:.5f} {y:.5f} {lab}\n")


# ---- panel definitions ----
splits = load_angles(os.path.join(DATA, "baz_splits.txt"))
nulls = load_angles(os.path.join(DATA, "baz_nulls.txt"))
candidates = load_angles(os.path.join(DATA, "baz_all.txt"))
fastdir = [a % 180 for a in load_angles(os.path.join(DATA, "fastdir_splits.txt"))]
# a fast direction is an axis, so each one is drawn at phi and phi+180
fastdir_both_ends = fastdir + [a + 180 for a in fastdir]

panels = {
    "fastdir":    dict(label="Fast direction", bin_angles=fastdir_both_ends,
                       stats_angles=fastdir, axial=True),
    "splits":     dict(label="Split back-azimuth", bin_angles=splits,
                       stats_angles=splits, axial=False),
    "nulls":      dict(label="Null back-azimuth", bin_angles=nulls,
                       stats_angles=nulls, axial=False),
    "candidates": dict(label="All candidate back-azimuth", bin_angles=candidates,
                       stats_angles=candidates, axial=False),
}

# shared radial max: largest single-bin percent across all four panels
all_bins = {}
max_pct = 0.0
for k, p in panels.items():
    n = len(p["stats_angles"])
    all_bins[k] = bin_percent(p["bin_angles"], n) if n > 0 else []
    if all_bins[k]:
        max_pct = max(max_pct, max(b[2] for b in all_bins[k]))

rmax_nice = math.ceil(max_pct/5.0)*5.0 if max_pct > 0 else 10.0
rmax_padded = rmax_nice*1.15

with open(os.path.join(OUT, "shared_Rmax.txt"), "w") as f:
    f.write(f"{rmax_padded:.4f}\t{rmax_nice:.4f}\n")
write_rings(os.path.join(OUT, "grid_rings.txt"), rmax_nice)
write_spokes(os.path.join(OUT, "grid_spokes.txt"), rmax_nice)
write_cardinal(os.path.join(OUT, "cardinal_labels.txt"), rmax_nice)

summary_lines = ["panel\tlabel\tn\tmean_dir_deg\tci95_deg\tR\trayleigh_p\taxial"]
for k, p in panels.items():
    write_wedges(os.path.join(OUT, f"{k}_wedges.txt"), all_bins[k])
    s = circ_stats(p["stats_angles"], p["axial"])
    with open(os.path.join(OUT, f"{k}_meta.txt"), "w") as f:
        f.write(f"{s['n']}\t{'EMPTY' if s['n'] == 0 else 'OK'}\n")
    if s["n"] == 0:
        summary_lines.append(f"{k}\t{p['label']}\t0\tNA\tNA\tNA\tNA\t{p['axial']}")
    else:
        sig = "significant (p<0.05)" if s["p"] < 0.05 else "not significant"
        ci_txt = f"+{s['ci_hi']:.1f}/{s['ci_lo']:.1f}"
        summary_lines.append(
            f"{k}\t{p['label']}\t{s['n']}\t{s['mean_dir']:.1f}\t{ci_txt}\t{s['R']:.3f}\t{s['p']:.2e} ({sig})\t{p['axial']}"
        )

with open(os.path.join(OUT, "stats_summary.txt"), "w") as f:
    f.write("\n".join(summary_lines) + "\n")

print("\n".join(summary_lines))
print(f"\nshared Rmax (nice) = {rmax_nice}%,  padded plot range = {rmax_padded:.2f}%")
