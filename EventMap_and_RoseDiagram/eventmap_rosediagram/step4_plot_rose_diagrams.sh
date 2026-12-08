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

BLUE="0/114/178"
J="-JX5.4c/5.4c"

gmt begin figures/fig_rose pdf
    gmt set FONT_ANNOT_PRIMARY=14p,Helvetica-Bold FONT_LABEL=14p,Helvetica-Bold

    # 18.3 cm total width, 2 columns: 2*8.7 + 0.9 gap
    gmt subplot begin 2x2 -Fs6.0c/6.0c -M0.5c/0.6c

    panel_i=0
    for k in candidates splits nulls fastdir; do
        gmt subplot set $panel_i
        panel_i=$((panel_i+1))

        n=$(awk '{print $1}' ${RD}/${k}_meta.txt)
        status=$(awk '{print $2}' ${RD}/${k}_meta.txt)

        # radial scale of this panel (shared, or its PANEL_RMAX override)
        RPAD=$(awk '{print $1}' ${RD}/${k}_Rmax.txt)
        RNICE=$(awk '{print $2}' ${RD}/${k}_Rmax.txt)
        # half-circle panels (fast directions, 180-360): shift the frame so
        # the half disc sits in the middle of the panel, at the same scale
        SPAN0=$(awk '{print $1}' ${RD}/${k}_span.txt)
        if [ "$SPAN0" = "180" ]; then
            HALF=1
            R=$(awk -v p=$RPAD -v r=$RNICE 'BEGIN{printf "-R%.4f/%.4f/-%.4f/%.4f", -r/2-p, -r/2+p, p, p}')
        else
            HALF=0
            R="-R-${RPAD}/${RPAD}/-${RPAD}/${RPAD}"
        fi

        gmt basemap $R $J -B0 --MAP_FRAME_PEN=0p,white

        if [ "$status" = "EMPTY" ]; then
            printf "0 0 No observations\n" | gmt text $R $J -F+f10p,Helvetica-Bold+jCM -N
            continue
        fi

        # polar grid, scaled to this panel's outer ring
        gmt plot ${RD}/${k}_grid_spokes.txt $R $J -W0.25p,gray75
        gmt plot ${RD}/${k}_grid_rings.txt  $R $J -W0.25p,gray70

        # frequency wedges (percent of n); -N so a bar longer than the
        # outer ring is drawn in full instead of clipped at the frame
        gmt plot ${RD}/${k}_wedges.txt $R $J -G${BLUE} -W0.4p,black -N

        if [ "$HALF" = "1" ]; then
            # N and S just beyond the ends of the straight edge, W as usual
            awk -v r=$RNICE '$3=="W"' ${RD}/${k}_cardinal_labels.txt | \
                gmt text $R $J -F+f21p,Helvetica-Bold+jCM -N
            printf "0 %.4f N\n" $(awk -v r=$RNICE 'BEGIN{print r*1.06}') | \
                gmt text $R $J -F+f21p,Helvetica-Bold+jCB -N
            printf "0 %.4f S\n" $(awk -v r=$RNICE 'BEGIN{print -r*1.06}') | \
                gmt text $R $J -F+f21p,Helvetica-Bold+jCT -N
        else
            gmt text ${RD}/${k}_cardinal_labels.txt $R $J -F+f21p,Helvetica-Bold+jCM -N
        fi

        if [ "$HALF" = "1" ]; then
            # percent labels on the straight edge, below the centre
            awk -v r=$RNICE 'BEGIN{
                printf "0 %.4f %g%%\n", -r/2, r/2;
                printf "0 %.4f %g%%\n", -r,   r}' | \
                gmt text $R $J -F+f15p,Helvetica,gray30+jLB -D0.08c/0.05c -N
            # sample size inside the half disc, in the lower sector where
            # there are no bars; a white box keeps grid lines out of the text
            awk -v r=$RNICE -v n=$n 'BEGIN{print -r*0.42, -r*0.66, "n = " n}' | \
                gmt text $R $J -F+f16p,Helvetica-Bold+jCM -Gwhite -C0.04c/0.02c -N
        else
            # percent labels on the two reference rings, along the NE spoke
            awk -v r=$RNICE 'BEGIN{s=sqrt(2)/2;
                printf "%.4f %.4f %g%%\n", r/2*s, r/2*s, r/2;
                printf "%.4f %.4f %g%%\n", r*s,   r*s,   r}' | \
                gmt text $R $J -F+f15p,Helvetica,gray30+jLB -D0.05c/0.05c -N

            # sample size, inside the circle at the bottom of the panel
            awk -v r=$RNICE -v n=$n 'BEGIN{print 0, -r*0.62, "n = " n}' | \
                gmt text $R $J -F+f18p,Helvetica-Bold+jCM -N
        fi
    done
    gmt subplot end
gmt end
