# Galápagos Shear-Wave Splitting Study: Figures and Scripts

Code and data to reproduce the figures of the Galápagos shear-wave splitting study, which uses data from the Marine IGUANA ocean-bottom seismometer experiment (March 2023 – July 2024). Each folder is self-contained, with its own inputs, scripts and output figures. Most folders also have their own README.

| Folder | Figures | Contents |
|---|---|---|
| [`Galapagos_SWS_Maps/`](Galapagos_SWS_Maps/) | Figures 1, 5 and 6; Supplementary Figure 4 | GMT maps of the station locations and the shear-wave splitting results on regional bathymetry |
| [`EventMap_and_RoseDiagram/`](EventMap_and_RoseDiagram/eventmap_rosediagram/) | Figure 2 | Global map of the teleseismic events, plus rose diagrams of their back-azimuths and of the fast directions |
| [`Splitting_Data_Analysis_Figures/`](Splitting_Data_Analysis_Figures/) | Figure 3; Supplementary Figures 1, 2 and 3 | Signal-to-noise analysis and recommended frequency band, event histograms, and null-measurement analyses |
| [`Null_test/`](Null_test/) | Supporting tests | Statistical tests of whether null back-azimuths line up with each station's fast or slow axis: a permutation test of nulls against splits, comparisons of nulls and splits against the Global CMT catalogue, and robustness checks |

## How to use
Open the README in the folder for the figure you want. It lists the inputs, the software needed and the commands to run. Scripts find their data relative to their own location, so you don't need to edit any paths.

## Software
Across all folders the code uses GMT 6, MATLAB (base MATLAB, no toolboxes; R2016b or later), Python 3 (numpy, pandas, scipy, matplotlib, openpyxl, obspy, librosa), bash and csh. No single figure needs all of these. Check the README in each folder for exactly what that figure requires.

## Repository layout
```
Galapagos_ShearWaveSplitting_study/
├── README.md                          this file
├── Galapagos_SWS_Maps/                Figures 1, 5, 6 and Supp. Fig. 4 (GMT)
├── EventMap_and_RoseDiagram/          Figure 2 (MATLAB, Python, GMT)
├── Splitting_Data_Analysis_Figures/   Figure 3 and Supp. Figs. 1–3 (Python, MATLAB)
└── Null_test/                         null vs. fast-axis statistical tests (MATLAB, Python)
```

## Contact
Oluwatofunmi Adeboye. Please open an issue on this repository with questions or problems.
