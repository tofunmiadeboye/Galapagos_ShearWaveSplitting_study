# Script for Figure 2: Event map and rose diagrams (all candidate event backazimuths, splits backazimuths, null backazimuths and fast direction (split))

This folder contains the code and data needed to reproduce Figure 2 of the Galapagos shear-wave splitting study, which shows the teleseismic events used in the analysis.

| Figure | What it shows | Scripts | Output in `figures/` |
|---|---|---|---|
| Figure 2, panel a | Global map of the candidate events and of the events that gave a splitting measurement, colored by depth and sized by magnitude | `step1_export_event_data.m`, then `step3_plot_event_map.sh` | `fig_eventmap.pdf` |
| Figure 2, panels b-e | Rose diagrams of the back-azimuths of all candidate events, of all split measurements and of all null measurements, and of the fast directions | `step1_export_event_data.m`, `step2_make_rose_data.py`, then `step4_plot_rose_diagrams.sh` | `fig_rose.pdf` |

## Tools
- MATLAB (no toolboxes)
- Python (standard library only)
- GMT (v6.6.0)
- bash

## Inputs
Both inputs are in `input/`. No path needs to be edited: every script finds
`input/`, `data/` and `figures/` relative to its own location.

| File | Contents |
|---|---|
| `harvardCMT.mat` | Global CMT catalog in the format distributed with SplitLab (structure `cmt` with fields `year`, `month`, `day`, `lat`, `long`, `depth`, `Mw`) |
| `splitting_results.xlsx` | Splitting measurements exported from SplitLab, one row per station-event pair. Columns used: `Station`, `Station Lat`, `Station Lon`, `Date`, `JulianDay`, `Lat`, `Long`, `Backazimuth`, `PhiEV_strike`, `Manual` |

The `Manual` column holds the quality assigned to each measurement: 
`Good` or `Fair` for splits and `Null` for nulls.

## How to run
Run the four steps in order from this folder:
```
matlab -batch "step1_export_event_data"
python3 step2_make_rose_data.py
./step3_plot_event_map.sh
./step4_plot_rose_diagrams.sh
```

| Step | Script | Reads | Writes |
|---|---|---|---|
| 1 | `step1_export_event_data.m` | `input/` | `data/*.txt` |
| 2 | `step2_make_rose_data.py` | `data/baz_*.txt`, `data/fastdir_splits.txt` | `data/rose/` |
| 3 | `step3_plot_event_map.sh` | `data/` | `figures/fig_eventmap.pdf` (Figure 2, panel a) |
| 4 | `step4_plot_rose_diagrams.sh` | `data/rose/` | `figures/fig_rose.pdf` (Figure 2, panels b-e) |

Two PDFs are combined into Figure 2 by hand; the panel letters and headings of the rose diagrams are added at that stage. The rose diagrams are, in order:
| Position | Panel | Contents |
|---|---|---|
| Top left | b | Back-azimuths of all candidate events |
| Top right | c | Back-azimuths of all split measurements |
| Bottom left | d | Back-azimuths of all null measurements |
| Bottom right | e | Fast directions of all split measurements |

## Please Note:
- **Candidate events** are CMT events with Mw >= 6.0 between 23 March 2023
  and 4 July 2024 (Deployment Date for the MARINE Iguana Experiment) that lie 85-150 degrees from at least one station.
- **Counts.** Panel b counts candidate events (n = 119). Panels c-e count every station-event
  measurement: 69 Good/Fair splits in c and e, 47 nulls in d. The split/null outcome and the fast
  direction vary from station to station for the same event, so no measurement is dropped. The
  back-azimuth of one event differs by at most 3.6 degrees between stations, so the extra
  measurements make some bars taller without adding new directions. The event map (panel a) still
  shows each event once (21 split events, 18 null events, 11 of them in both).
- **Reference point.** The star on the map, the ray paths and the candidate back-azimuths use the 
  centroid of the station array. Split and null
  back-azimuths are taken from the splitting results.
- **Rose diagrams** use 10-degree bins and show percent of n on a radial
  scale. Panels b and e have an outer ring of 20% (longest bars 16.8% and 15.9%) and panels c and
  d have 35% (longest bars 33.3% and 31.9%), so every bar stays inside its circle. The
  per-panel rings are set by `PANEL_RMAX` in `step2_make_rose_data.py`. Panels c, d and e are drawn as 180-360 degree half circles (set by
  `HALF_PANELS` in `step2_make_rose_data.py`): every split and null back-azimuth lies between 245
  and 325 degrees, and the script stops if any angle falls outside the half circle. Panel b stays a
  full circle because some candidate events lie to the east. Fast directions are axial
  (phi = phi - 180) and are drawn once, at phi + 180, so they compare directly with the
  back-azimuths. They are the eigenvalue-method values (`PhiEV_strike`), the same phi reported in Table 1. `BAR_ZOOM` in `step2_make_rose_data.py` (default 1.15) sets how large
  the wedges and rings are drawn within each panel.
- **Statistics** in `data/rose/stats_summary.txt` are the circular mean direction, a bootstrap 95% confidence 
  interval, the mean resultant length R and the Rayleigh test p-value.