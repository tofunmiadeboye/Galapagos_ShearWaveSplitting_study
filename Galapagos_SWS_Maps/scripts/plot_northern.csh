#!/bin/csh -ef
# Northern map; called by run_northern.sh.
# Extent is west/east/south/north in decimal degrees.
set psfile = Northern_hotspot_map
set tscale = 1.25
set tscale_null = 0.8
set R = "-97/-87.3/-0.15/3.5"
set proj = M7.0i
set grdfile = GMRTv4_5_0_200m.nc
set cpt = bath.cpt
set Btop = "pa1f0.5SWen"
gmt gmtset MAP_FRAME_WIDTH 3p
gmt gmtset MAP_TICK_LENGTH_PRIMARY 2p/1p
gmt gmtset PS_PAGE_ORIENTATION portrait PROJ_LENGTH_UNIT inch 
gmt gmtset FORMAT_GEO_MAP dddF FONT_HEADING 11
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 3p MAP_ANNOT_OFFSET_SECONDARY 3p MAP_FRAME_PEN thin,black MAP_DEFAULT_PEN thin,black
gmt gmtset FORMAT_FLOAT_MAP %.0f
gmt makecpt -Coleron -T-4/1/0.25 -Z >! bath.cpt
gmt grdgradient $grdfile -Ggradient_200m.nc -A315 -Nt0.7
gmt grdimage $grdfile -R$R -J$proj -X0.75 -Y3 -C$cpt -Igradient_200m.nc -t40 -E600 -P -K >! $psfile.ps
gmt gmtset FONT_LABEL 14p,Helvetica-Bold,black
gmt gmtset FONT_ANNOT_PRIMARY 14p,Helvetica,black
gmt psxy Sinton_axis.xy -J -R -W1.8p,white,6_3:0p -K -O >> $psfile.ps
gmt psxy Sinton_axis.xy -J -R -W0.9p,black,6_3:0p -K -O >> $psfile.ps
gmt gmtset -Vl FORMAT_FLOAT_OUT %.0f FONT_ANNOT_PRIMARY 10p
gmt pscoast -J$proj -R$R -W0.6p,black -Dh -O -K >> $psfile.ps
# Pseudofaults of the westward-propagating GSC
gmt psxy GSC_pseudofaults.xy -R$R -J$proj -W1.2p,white -O -K >> $psfile.ps
gmt psxy GSC_pseudofaults.xy -R$R -J$proj -W0.8p,94/60/153 -O -K >> $psfile.ps
echo "-95.80 1.80 95.61 0.30i" | gmt psxy -R$R -J$proj -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps
echo "-95.80 2.60 40.16 0.513i" | gmt psxy -R$R -J$proj  -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps
set orange = 255/200/0
set red = 250/90/0 
gmt psxy landstation_null.txt -J -R -St.13 -G255/255/255 -Wthinner,0 -K -O >> $psfile.ps
gmt psxy gmt_landvectors.txt -J -R -St.13 -G255/100/100 -Wthinner,0 -K -O -V >> $psfile.ps 
gmt psxy gmt_landvectors.txt -R$R -J$proj -SV0.0c+e -W2.25p,white -K -O >> $psfile.ps
gmt psxy MARINE_iguana.txt -J -R -Sc0.04 -G255/255/0 -Wthinner,0 -K -O -V >> $psfile.ps
gmt psxy gmt_obs_stacked_new_eigen.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W4.8p,$red -K -O >> $psfile.ps
gmt psxy gmt_obs_all_skks_nulls_new.txt -R$R -J$proj -SV0.04 -i0,1,2,3+s$tscale_null -W2.25p,25/25/25 -K -O >> $psfile.ps
gmt psxy gmt_obs_all_skks_nulls_new.txt -R$R -J$proj -SV0.04 -i0,1,2,3+s$tscale_null -W2.1p,100/100/100 -K -O >> $psfile.ps
gmt psxy gmt_obs_all_sks_nulls_new.txt -R$R -J$proj -SV0.04 -i0,1,2,3+s$tscale_null -W2.25p,25/25/25 -K -O >> $psfile.ps
gmt psxy gmt_obs_all_sks_nulls_new.txt -R$R -J$proj  -SV0.04 -i0,1,2,3+s$tscale_null -W2.1p,100/100/100 -K -O >> $psfile.ps
gmt psxy gmt_obs_sks_fair_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,$orange -K -O >> $psfile.ps
gmt psxy gmt_obs_skks_fair_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,$orange -K -O >> $psfile.ps
gmt psxy gmt_obs_sks_good_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,white -K -O >> $psfile.ps
gmt psxy gmt_obs_skks_good_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,white -K -O >> $psfile.ps
echo "-88 0.08 90 0.20" | gmt psxy -R$R -J$proj -SV0.0c+e+jc -i0,1,2,3+s$tscale -W2.25p,white -K -O >> $psfile.ps
echo "-88 0.08 1 s" | gmt pstext -R$R -J$proj -D0.14i/0i -F+f14p,Helvetica,white+jML -K -O >> $psfile.ps
gmt psxy unreliablemeasurement.txt -J$proj -R$R -Sc0.14 -G150/150/150 -Wthinner,0 -K -O >> $psfile.ps
gmt psxy unreliablemeasurement.txt -J$proj -R$R -Sc0.070 -G255/255/0 -Wthinner,0 -K -O >> $psfile.ps


# Geographic frame (no elevation color bar)
gmt psbasemap -R$R -J$proj -B$Btop -O >> $psfile.ps
gmt psconvert $psfile.ps -Tf -A -E300
gmt psconvert $psfile.ps -Tg -A -E300
