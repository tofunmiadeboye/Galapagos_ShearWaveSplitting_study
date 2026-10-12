# Script for Figure 2: Event map and rose diagrams (all candidate event backazimuths, splits backazimuths, null backazimuths and fast direction (split))

This folder contains the code and data needed to reproduce Figure 2 of the Galapagos shear-wave splitting study, which shows the teleseismic events used in the analysis.

| Figure | What it shows | Scripts | Output in `figures/` |
|---|---|---|---|
| Figure 2, panel a | Global map of the candidate events and of the events that gave a splitting measurement, colored by depth and sized by magnitude | `step1_export_event_data.m`, then `step3_plot_event_map.sh` | `fig_eventmap.pdf` |
| Figure 2, panels b-e | Rose diagrams of the back-azimuths of all candidate events, of the split events and of the null events, and of the fast directions | `step1_export_event_data.m`, `step2_make_rose_data.py`, then `step4_plot_rose_diagrams.sh` | `fig_rose.pdf` |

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
| `splitting_results.xlsx` | Splitting measurements exported from SplitLab, one row per station-event pair. Columns used: `Station`, `Station Lat`, `Station Lon`, `Date`, `JulianDay`, `Lat`, `Long`, `Backazimuth`, `PhiSC_strike`, `Manual` |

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
| Top right | c | Back-azimuths of events with a split |
| Bottom left | d | Back-azimuths of events with a null |
| Bottom right | e | Fast directions of the split events |

## Please Note:
- **Candidate events** are CMT events with Mw >= 6.0 between 23 March 2023
  and 4 July 2024 (Deployment Date for the MARINE Iguana Experiment) that lie 85-150 degrees from at least one station.
- **Event counts.** An event recorded at several stations is counted once, so the sample sizes in the
  rose diagrams are numbers of events, not  numbers of measurements.
- **Reference point.** The star on the map, the ray paths and the candidate back-azimuths use the 
  centroid of the station array. Split and null
  back-azimuths are taken from the splitting results.
- **Rose diagrams** use 10-degree bins and show percent of n on a radial
  scale shared by all four panels. Fast directions are axial and are drawn
  at both phi and phi + 180.
- **Statistics** in `data/rose/stats_summary.txt` are the circular mean direction, a bootstrap 95% confidence 
  interval, the mean resultant length R and the Rayleigh test p-value.