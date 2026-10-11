# Marine IGUANA station and shear-wave splitting maps

GMT scripts for generating the station-location map and shear-wave splitting maps used in the manuscript. The maps show regional bathymetry, ridge geometry, station locations and hotspot-frame absolute plate-motion arrows, with additional layers selected for each figure.

## Manuscript figure correspondence

Each output is saved as both PDF and PNG in `figures/`. The numbers used by `run_figure.sh` select a plotting option; they are not manuscript figure numbers.

| Output filename (without extension) | Manuscript figure | Map contents |
|---|---|---|
| `Station_numbers` | Figure 1 | Labeled OBS stations, land stations, ridge geometry and absolute plate-motion arrows |
| `figure_1_all_splits` | Figure 5 | Individual Good/Fair SKS and SKKS splits, stacked results, nulls and splitting legend |
| `figure_2_isochrons` | Figure 6a | Stacked results and selected individual splits, nulls, labeled isochrons, the southern EPR–GSC crustal boundary and splitting legend |
| `figure_3_hotspot` | Figure 6b | Stacked results and selected individual splits, nulls and local hotspot-frame plate-motion directions |
| `figure_4_summary` | Figures 6c, 6d and S4 | Summary map used for these panels, with stacked results, selected individual splits and nulls |

`figure_4_summary` produces one map used for Figures 6c, 6d and S4; it does not generate three separately named outputs. Any panel-specific annotations added during manuscript preparation are separate from this map export.

## Requirements

- GMT 6 with the high-resolution GSHHG coastline data used by `-Dh`.
- Ghostscript (`gs`).
- Bash, C shell (`csh`) and standard Unix command-line utilities.

The scripts and input files must retain the relative folder structure shown below.

## Generate the maps

Open Terminal in the main project folder.

Generate the four splitting maps:

```bash
bash run_all.sh
```

Generate the station map for manuscript Figure 1:

```bash
bash run_stations.sh
```

Generate all five map outputs:

```bash
bash run_all.sh && bash run_stations.sh
```

Generate one splitting map:

```bash
bash run_figure.sh 1   # Manuscript Figure 5
bash run_figure.sh 2   # Manuscript Figure 6a
bash run_figure.sh 3   # Manuscript Figure 6b
bash run_figure.sh 4   # Map used for Figures 6c, 6d and S4
```

Completed PDFs and PNGs are saved in `figures/`. Existing outputs with the same names are replaced on a successful run. Intermediate files are created in a temporary system folder and removed when the runner exits; no project `build/` folder is required. If plotting fails, the runner prints its diagnostic messages in Terminal and stops.

## Folder structure

```text
Galapagos_Splittn/
├── README.md
├── run_all.sh
├── run_figure.sh
├── run_stations.sh
├── scripts/
│   ├── plot_figure.csh
│   ├── plot_stations.csh
│   ├── legend_all.txt
│   └── legend_summary.txt
├── data/
│   ├── grids/
│   ├── tables/
│   └── tectonics/
├── symbols/
│   └── no_measurement.def
└── figures/
```

| Location | Purpose |
|---|---|
| `scripts/plot_figure.csh` | GMT commands for the four splitting maps; conditions on `$figure` select the optional layers |
| `scripts/plot_stations.csh` | GMT commands for the labeled station map |
| `scripts/legend_all.txt` | Splitting legend used for manuscript Figure 5 |
| `scripts/legend_summary.txt` | Splitting legend used for manuscript Figure 6a |
| `data/grids/` | Bathymetric elevation and smoothed seafloor-age grids |
| `data/tables/` | Station coordinates, splitting and null plotting tables, and hotspot-frame velocity predictions |
| `data/tectonics/` | Ridge geometry and interpreted southern EPR–GSC crustal boundary |
| `symbols/` | Custom plotting symbols |
| `figures/` | Generated PDF and PNG maps |

## Editing the figures

Edit `scripts/plot_figure.csh` to change splitting-map colors, line widths, labels, scales or layer selection. Edit `scripts/plot_stations.csh` to change the station map. Edit the legend text files to change the splitting legend entries. The runners normally do not need editing.

The current splitting-map configuration includes labeled isochrons and the southern boundary only in manuscript Figure 6a. Local hotspot-frame ticks appear in Figure 6b. Splitting legends and elevation color bars appear in Figure 5 and Figure 6a. All splitting maps include the two large absolute plate-motion arrows and the 1-second splitting scale.

## Plotting conventions

- Geographic coordinates are longitude and latitude in decimal degrees.
- Plate-motion azimuths are measured clockwise from north.
- Local hotspot-frame tick orientations are calculated from the eastward and northward velocities in `midpoint_cocosplate_hotspotframe.txt` and `midpoint_nazcaplate_hotspotframe.txt`.
- Local model ticks have a fixed plotting length; their length does not represent speed.
- The two large absolute plate-motion arrows use HS2-NUVEL1A hotspot-frame predictions, with lengths proportional to their specified speeds.
- Splitting-vector lengths represent delay time according to the plotted 1-second scale. Null symbols do not represent delay times.
- Plotting tables can contain multiple vector rows for one measurement. Their row counts should not be interpreted as numbers of independent measurements.
- The scripts render existing measurement results; they do not perform the underlying shear-wave splitting analysis.
