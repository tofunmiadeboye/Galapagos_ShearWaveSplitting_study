#!/bin/bash
# step3_plot_event_map.sh
#
# Global map of the teleseismic events (panel a): every candidate event and
# its great-circle path to the array, with the events that produced a
# splitting measurement (split or null) colored by depth and sized by Mw.
# Reads the files written by step1_export_event_data.m.
# Output: figures/fig_eventmap.pdf
cd "$(dirname "$0")"
mkdir -p figures

REFLON=$(awk '{print $1}' data/station.txt)

# Depth colormap, 0-700 km
gmt makecpt -Cviridis -T0/700/50 -Z > data/depth.cpt

# Mid-colormap fill for the magnitude-legend circles
MIDCOLOR=$(awk '$1==300{print $2; exit}' data/depth.cpt)
[ -z "$MIDCOLOR" ] && MIDCOLOR="65/171/93"

gmt begin figures/fig_eventmap pdf
    gmt set MAP_FRAME_PEN=1p,black \
            FONT_TITLE=20p,Helvetica-Bold FONT_LABEL=18p,Helvetica-Bold \
            FONT_ANNOT_PRIMARY=16p,Helvetica

    # Mollweide projection centered on the array
    gmt coast -Rd -JW${REFLON}/16c -Ggray55 -Swhite -W0.4p,black -Ba30 -Dc -A5000

    # great-circle path of every candidate event back to the array
    gmt plot data/raypaths_candidates.txt -W0.15p,gray50 -t60

    # every candidate event (open circles)
    gmt plot data/candidates.txt -Sc0.10c -Gwhite -W0.3p,gray40

    # events with a splitting measurement: colored by depth, sized by magnitude.
    # Sorted largest-first so smaller circles are drawn on top and stay visible.
    # Columns: lon lat depth size
    sort -k4,4nr data/map_measurements.txt | gmt plot -Sc -Cdata/depth.cpt -W0.4p,black

    # array centroid
    gmt plot data/station.txt -Sa0.45c -Gorange -W0.6p,black

    gmt colorbar -Cdata/depth.cpt -DJCB+w9c/0.35c+o0/1c+h -Bxaf+l"Depth (km)"

    # Mw legend: three partly overlapping circles to the right of the colorbar.
    # Diameters are magToSize(6), magToSize(7), magToSize(8) from
    # step1_export_event_data.m
    gmt inset begin -Dx11.65c/-0.80c+w3.0c/2.4c+jML
        gmt plot -R0/3.0/0/2.4 -JX3.0c/2.4c -Sc0.65c -G${MIDCOLOR} -W0.6p,black <<< "1.5 0.70"
        gmt plot -Sc0.40c -G${MIDCOLOR} -W0.6p,black <<< "1.5 1.05"
        gmt plot -Sc0.15c -G${MIDCOLOR} -W0.6p,black <<< "1.5 1.35"
        gmt text -F+f18p,Helvetica-Bold+jCM <<< "1.5 2.20 Mw"
        gmt text -F+f13p,Helvetica+jLM << EOF
2.25 0.50 8.0
2.25 1.05 7.0
2.25 1.60 6.0
EOF
    gmt inset end
gmt end
