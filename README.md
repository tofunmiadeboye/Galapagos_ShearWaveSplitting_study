# Galápagos Shear-Wave Splitting Study: Figures and Scripts

Code and data to reproduce the figures of the Galápagos shear-wave splitting study from the Marine IGUANA ocean-bottom seismometer Experiment. Each folder is self-contained, with its own inputs, scripts, output figures and README.

| Folder | Figures | Contents |
|---|---|---|
| [`Galapagos_SWS_Maps/`](Galapagos_SWS_Maps/) | Figures 1, 5 and 6; Supplementary Figure 4 | GMT maps of the station locations and of the shear-wave splitting results on regional bathymetry|
| [`EventMap_and_RoseDiagram/`](EventMap_and_RoseDiagram/eventmap_rosediagram/) | Figure 2 | Global map of the teleseismic events and rose diagrams of their back-azimuths and of the fast directions |
| [`Splitting_Data_Analysis_Figures/`](Splitting_Data_Analysis_Figures/) | Figure 3; Supplementary Figures 1, 2 and 3 | Signal-to-noise analysis and recommended frequency band, event histograms, and null-measurement analyses |

## How to use?
Open the README in each folder for the figure you want. It lists the inputs, the tools needed and the commands to run. Scripts find their data relative to their own location, so no paths need to be edited.

## Software
Across the three folders: GMT 6, MATLAB (no toolboxes), Python 3 (numpy, pandas, scipy, matplotlib, openpyxl, obspy, librosa), bash and csh. No single figure needs all of these, it is important to reach each folder README which states all requirements.
