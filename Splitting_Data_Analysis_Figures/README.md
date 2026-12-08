# Code for Figure 3 and Supplementary Figures 1, 2 and 3

This folder contains the code and data needed to reproduce Figure 3 and Supplementary Figures 1, 2 and 3 of the Galapagos shear-wave splitting study.

| Figure | What it shows | Script | Output in `figures/` |
|---|---|---|---|
| Figure 3, panels a-b | (a) Noise and SKS-window power spectra and (b) signal-to-noise ratio with the skew-normal fit and its 90% recommended frequency band, for a Good split (20 May 2023) and a Fair split (18 Sep 2023) at station G31, side by side (you can always change the station and events) | `plot_sks_snr_single_event.py` | `sks_snr_G31_good_vs_fair_HH1.pdf` |
| Figure 3, panel d | Peak signal-to-noise ratio against the recommended frequency band for every candidate event at station G31 | `plot_sks_snr_band_all_events.py` | `sks_snr_band_G31_HH1.pdf` |
| Supplementary Figure 1 | Candidate earthquakes, splits, nulls and the fraction with a result, binned by depth and magnitude (counted per earthquake) and by back-azimuth and epicentral distance (counted per station–earthquake pair) | `plot_event_histograms.m` | `event_histograms.pdf` |
| Supplementary Figure 2 | (a) Back-azimuths of the null measurements relative to each station's mean fast axis, against the distribution expected by chance; (b) binomial test of the alignment | `plot_null_baz_vs_fast_axis.m` | `null_baz_vs_fast_axis.pdf`, `.xlsx` (ΔBAZ of every null plotted), `null_baz_alignment_test.txt` (ranges and test result) |
| Supplementary Figure 3 | Back-azimuths of the null measurements compared with the HS2-NUVEL1A plate-motion direction | `plot_null_vs_plate_motion.py` | `null_vs_plate_motion.pdf`, `.png` |

Figure 3 is assembled from two PDFs: panels a-b from the single-event script and panel d from the all-events script.

Two further files support Figure 3 and are not run to make a figure:
- `sks_snr_band.py` holds the calculation shared by the two SNR scripts (arrival times, spectra, signal-to-noise ratio, skew-normal fit) and the analysis settings. The scripts import it automatically.
- `fetch_event_origins.py` looks up the origin time of each event in the USGS catalog and saves the table the SNR scripts read. Its output is already provided (see "How to run").

## Folder layout
```
Plots_types/
  README.md
  plot_sks_snr_single_event.py      Figure 3, panels a-b
  plot_sks_snr_band_all_events.py   Figure 3, panel d
  sks_snr_band.py                   shared SNR calculation for Figure 3
  fetch_event_origins.py            builds input/event_origins_G31.csv
  plot_event_histograms.m           Supplementary Figure 1
  plot_null_baz_vs_fast_axis.m      Supplementary Figure 2
  plot_null_vs_plate_motion.py      Supplementary Figure 3
  input/                            all data read by the scripts
  figures/                          all figures written by the scripts
```

## Tools

- MATLAB, no toolboxes (Supplementary Figures 1 and 2)
- Python with numpy, pandas, scipy, matplotlib and openpyxl
  (Figure 3, Supplementary Figure 3); Figure 3 also needs obspy and librosa

## Inputs

All inputs are in `input/`. No path needs to be edited: every script finds
`input/` and `figures/` relative to its own location.

| File | Contents | Used for |
|---|---|---|
| `splitting_results.xlsx` | Splitting measurements exported from SplitLab, one row per station-event pair | Supplementary Figures 1, 2, 3 |
| `harvardCMT.mat` | Global CMT catalog in the format distributed with SplitLab | Supplementary Figure 1 |
| `station_deployments.txt` | OBS deployment table: station number, type, ID, latitude, longitude, depth, deployment and recovery dates ("NOT RECOVERED" = no data) | Supplementary Figure 1 |
| `waveforms/G31/*.sac` | Two-hour, three-component seismograms of station G31 (10 samples per second), named `<event>.3H.G31.<channel>.sac`. Event location, magnitude and distance are in the SAC headers | Figure 3 |
| `event_origins_G31.csv` | Origin time and depth of each candidate event at G31, from the USGS ComCat catalog | Figure 3 |
| `midpoint_nazcaplate_hotspotframe.txt` | HS2-NUVEL1A velocities at reference points on the Nazca plate (longitude, latitude, east and north velocity in mm/yr) | Supplementary Figure 3 |
| `midpoint_cocosplate_hotspotframe.txt` | The same for the Cocos plate | Supplementary Figure 3 |
| `cocos_plate_stations.txt` | Stations on Cocos-plate crust, one per line; all other stations are treated as Nazca | Supplementary Figure 3 |

In `splitting_results.xlsx`, the `Manual` column holds the result assigned to each measurement: `Good` or `Fair` for splits and `Null` for nulls. A value of 65535 is SplitLab's flag for "no value".

## How to run

Run the commands from this folder. The figures are independent of each other
and can be made in any order.

```
# Figure 3
python3 plot_sks_snr_single_event.py          # panels a-b
python3 plot_sks_snr_band_all_events.py       # panel d

# Supplementary figures
matlab -batch "plot_event_histograms"         # Supplementary Figure 1
matlab -batch "plot_null_baz_vs_fast_axis"    # Supplementary Figure 2
python3 plot_null_vs_plate_motion.py          # Supplementary Figure 3
```

The MATLAB scripts can also be opened in MATLAB and run from the editor.
Each script saves its figure to `figures/` and prints the numbers quoted in
the text (event counts, median fast-axis error, number of nulls within 20
degrees, recommended frequency band).

**Settings for Figure 3.** The station, event and component
are set at the top of the two SNR scripts (`Station_Name`, `Events`,
`Channels`). The single-event script writes one PDF per component; the
figure uses the HH1 component. The analysis settings (noise and signal
windows, fitting band, threshold, magnitude and distance limits) are at the
top of `sks_snr_band.py`.

**Event origin times.** `input/event_origins_G31.csv` is provided, so the
figures can be made without an internet connection. Run
`python3 fetch_event_origins.py` only if waveforms are added or another
station is analysed. It queries the USGS catalog online and overwrites the
table, so re-running it for G31 may change the results slightly if the
catalog has been revised.

## Method notes

**Figure 3**

- SKS and S arrival times are predicted with TauP (iasp91) from the event
  origin time and depth.
- Power spectra come from a spectrogram with 100 s windows, averaged over a
  noise window 800 to 100 s before SKS and a signal window covering the
  100 s before S.
- The signal-to-noise ratio in dB is fitted with a skew-normal curve against
  log10(frequency) between 0.005 and 0.5 Hz. The central 90% of the fitted
  distribution is the recommended frequency band.
- Panel d uses events with Mw >= 6.0 at 85-150 degrees and shows those whose
  fitted peak signal-to-noise ratio is at least 2 dB. The fitted band of
  every event is also saved as `figures/sks_snr_band_G31_HH1.csv`.

**Supplementary Figure 1**

- Candidate events are Global CMT events with Mw >= 6.0 between 23 March
  2023 and 4 July 2024 that lie 85-150 degrees from at least one station.
- An event recorded at several stations is counted once as a split and once
  as a null.
- Candidates are binned from the centroid of the array, measured events
  from the station that recorded them. Candidates on a date with an accepted
  measurement are replaced by the measured entries so that the two counts
  are consistent within each bin.

**Supplementary Figure 2**

- For each null, the angle is taken between the event back-azimuth and the
  mean fast axis of the Good and Fair splits at the same station, folded to
  0-90 degrees. Only stations with both nulls and splits contribute.
- The station mean is the axial (angle-doubled) circular mean of the
  eigenvalue-method fast axes (`PhiEV_strike`).
- The dotted line is the median fast-axis uncertainty (`errPhiEV`) of the
  individual splits.
- Test against chance: if the null back-azimuths and the station-mean fast
  directions were unrelated, each random within its observed range, the
  probability p0 that one pair lies within 20 degrees is the fraction of the
  two ranges where they do (evaluated on a 2000 x 2000 grid). The chance of k
  or more of the n nulls doing so is the one-sided binomial
  P(X >= k) = sum over i = k..n of C(n,i) p0^i (1 - p0)^(n-i).
  Panel a shows the expected distribution of the angle; panel b shows the
  binomial probabilities with the observed count marked.

**Supplementary Figure 3**

- The predicted direction at each reference point is the compass bearing of
  its HS2-NUVEL1A velocity (Gripp & Gordon, 2002). Each station is compared
  with the nearest reference point on its own plate.
- An event recorded as a null at several stations is counted once.
- Back-azimuths and plate-motion directions are compared as axes, so
  differences range from 0 to 90 degrees.
- The p-value is a one-sided binomial test against the chance (40/180) that
  a random axis falls within 20 degrees of the prediction.
