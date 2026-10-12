#!/bin/bash
# step4_plot_rose_diagrams.sh
#
# 2x2 rose-diagram figure (panels b-e). Draws the geometry precomputed by
# step2_make_rose_data.py; run that script first.
# Output: figures/fig_rose.pdf
#
# Panel positions:
#   top left     (b) back-azimuths of all candidate events
#   top right    (c) back-azimuths of events with a split
#   bottom left  (d) back-azimuths of events with a null
#   bottom right (e) fast directions of the split events
# The panel letters and headings are not drawn here; they are added when
# this figure is placed next to the map (panel a).
cd "$(dirname "$0")"
mkdir -p figures

RD=data/rose
RPAD=$(awk '{print $1}' ${RD}/shared_Rmax.txt)
RNICE=$(awk '{print $2}' ${RD}/shared_Rmax.txt)

BLUE="0/114/178"
R="-R-${RPAD}/${RPAD}/-${RPAD}/${RPAD}"
J="-JX7.2c/7.2c"

gmt begin figures/fig_rose pdf
    gmt set FONT_ANNOT_PRIMARY=10p,Helvetica-Bold FONT_LABEL=10p,Helvetica-Bold

    # 18.3 cm total width, 2 columns: 2*8.7 + 0.9 gap
    gmt subplot begin 2x2 -Fs8.7c/8.7c -M0.9c/1.1c

    panel_i=0
    for k in candidates splits nulls fastdir; do
        gmt subplot set $panel_i
        panel_i=$((panel_i+1))

        n=$(awk '{print $1}' ${RD}/${k}_meta.txt)
        status=$(awk '{print $2}' ${RD}/${k}_meta.txt)

        gmt basemap $R $J -B0 --MAP_FRAME_PEN=0p

        if [ "$status" = "EMPTY" ]; then
            printf "0 0 No observations\n" | gmt text $R $J -F+f10p,Helvetica-Bold+jCM -N
            continue
        fi

        # polar grid, identical in every panel
        gmt plot ${RD}/grid_spokes.txt $R $J -W0.25p,gray75
        gmt plot ${RD}/grid_rings.txt  $R $J -W0.25p,gray70

        # frequency wedges (percent of n)
        gmt plot ${RD}/${k}_wedges.txt $R $J -G${BLUE} -W0.4p,black

        gmt text ${RD}/cardinal_labels.txt $R $J -F+f12p,Helvetica-Bold+jCM -N

        # percent labels on the two reference rings, along the NE spoke
        awk -v r=$RNICE 'BEGIN{s=sqrt(2)/2;
            printf "%.4f %.4f %.0f%%\n", r/2*s, r/2*s, r/2;
            printf "%.4f %.4f %.0f%%\n", r*s,   r*s,   r}' | \
            gmt text $R $J -F+f7p,Helvetica,gray40+jLB -D0.05c/0.05c -N

        # sample size, inside the circle at the bottom of the panel
        awk -v r=$RNICE -v n=$n 'BEGIN{print 0, -r*0.62, "n = " n}' | \
            gmt text $R $J -F+f9p,Helvetica-Bold+jCM -N
    done
    gmt subplot end
gmt end
