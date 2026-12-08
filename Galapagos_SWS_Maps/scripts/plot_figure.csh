#!/bin/csh -ef

# -----------------------------------------------------------------------------------------------------------------
# Called by run_all.sh or run_figure.sh from an isolated build directory..
# -------------------------------------------------------------------------------------------------------------------

set figure = $argv[1]
set psfile = $argv[2]
set tscale = 1.25
set tscale_null = 0.8
set R = "-97/-87.3/-3.3/4"
set proj = M7.0i
set grdfile = GMRTv4_5_0_200m.nc
set agegrid = SF_age_smooth15.nc
set cpt = bath.cpt
set Btop = "pa1f0SWen"

# -----------------------------------------------------------------------------------------------------------------
# Map settings and bathymetry used for all figures...
# -----------------------------------------------------------------------------------------------------------------

gmt gmtset MAP_FRAME_WIDTH 3p
gmt gmtset MAP_TICK_LENGTH_PRIMARY 2p/1p

gmt gmtset PS_PAGE_ORIENTATION portrait PROJ_LENGTH_UNIT inch 
gmt gmtset FORMAT_GEO_MAP D FONT_HEADING 11
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 3p MAP_ANNOT_OFFSET_SECONDARY 3p MAP_FRAME_PEN thin,black MAP_DEFAULT_PEN thin,black

gmt gmtset FORMAT_FLOAT_MAP %.0f

gmt makecpt -Coleron -T-4/1/0.25 -Z >! bath.cpt
gmt grdgradient $grdfile -Ggradient_200m.nc -A315 -Nt0.7
gmt grdimage $grdfile -R$R -J$proj -X0.75 -Y3 -C$cpt -Igradient_200m.nc -t40 -E600 -P -K >! $psfile.ps


# -----------------------------------------------------------------------------------------------------------------
# 3. Ridge axis and coastline for all figures...
# -----------------------------------------------------------------------------------------------------------------

gmt gmtset FONT_LABEL 14p,Helvetica-Bold,black
gmt gmtset FONT_ANNOT_PRIMARY 14p,Helvetica,black

gmt psxy Sinton_axis.xy -J -R -W1.8p,white,6_3:0p -K -O >> $psfile.ps
gmt psxy Sinton_axis.xy -J -R -W0.9p,black,6_3:0p -K -O >> $psfile.ps
gmt gmtset -Vl FORMAT_FLOAT_OUT %.0f FONT_ANNOT_PRIMARY 10p
gmt pscoast -J$proj -R$R -W0.6p,black -Dh -O -K >> $psfile.ps


# -----------------------------------------------------------------------------------------------------------------
# Labeled isochrons for Figure 2...
# -----------------------------------------------------------------------------------------------------------------

if ($figure == 2) then
    gmt grdcontour $agegrid -R$R -J$proj -C2.5 -L0.5/17.5 "-A5+f7p,Helvetica-Bold,15/35/70+ap+gwhite+c0.03i+u Ma" -Wc0.6p,black,4_3:0p -Wa0.65p,black,4_3:0p -Gl-88.4/-3.1/-88.4/3.7 -O -K >> $psfile.ps
endif

# -----------------------------------------------------------------------------------------------------------------
# Elevation Color bar (in km) if needed.
# -----------------------------------------------------------------------------------------------------------------

if ($figure == 1 || $figure == 2) then
    gmt psscale -R$R -J$proj -C$cpt -DjTR+w1.4i/0.09i+h+o0.20i/0.20i -F+gwhite+p0.6p,black+c0.08i -Bxa1f0.5+l"Elevation (km)" -O -K >> $psfile.ps
endif

# -----------------------------------------------------------------------------------------------------------------
# 4. Southern EPR-GSC crustal boundary for Figure 2 only
# -----------------------------------------------------------------------------------------------------------------

if ($figure == 2) then

gmt psxy southern_boundary_interpretation_I.xy -R$R -J$proj -W1.0p,white,6_3:0p -O -K >> $psfile.ps

endif

# -----------------------------------------------------------------------------------------------------------------
# Pseudofaults of the westward-propagating GSC (all figures)
# -----------------------------------------------------------------------------------------------------------------

gmt psxy GSC_pseudofaults.xy -R$R -J$proj -W1.2p,white -O -K >> $psfile.ps
gmt psxy GSC_pseudofaults.xy -R$R -J$proj -W0.8p,94/60/153 -O -K >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# 5. HS2-NUVEL1A absolute plate-motion arrows (all figures)
# -----------------------------------------------------------------------------------------------------------------
# Nazca Absolute plate motion: azimuth 95.61 degrees, speed 34.14 mm/yr; Cocos Absolute plate motion: 40.16, 58.42.
# The arrow lengths 0.30i and 0.513i represent the same speed scale for Nazca and Cocos APM respectively.
#-------------------------------------------------------------------------------------------------------------------
echo "-95.80 1.80 95.61 0.30i" | gmt psxy -R$R -J$proj -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps
echo "-95.80 2.60 40.16 0.513i" | gmt psxy -R$R -J$proj  -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps


# -----------------------------------------------------------------------------------------------------------------
# 6. Stations, land splits, stacked OBS splits and nulls (all figures)
# -----------------------------------------------------------------------------------------------------------------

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


# -----------------------------------------------------------------------------------------------------------------
# 7. All individual Good/Fair SKS/SKKS splits (Figure 1 only)
# -----------------------------------------------------------------------------------------------------------------

if ($figure == 1) then

gmt psxy gmt_obs_sks_fair_new.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W1.8p,$orange -K -O >> $psfile.ps
gmt psxy gmt_obs_skks_fair_new.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W1.8p,$orange -K -O >> $psfile.ps

gmt psxy gmt_obs_sks_good_new.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W1.8p,white -K -O >> $psfile.ps
gmt psxy gmt_obs_skks_good_new.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W1.8p,white -K -O >> $psfile.ps

gmt psxy gmt_obs_skks_fair_new.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W1.6p,20/20/20,1.6_2:0p -K -O >> $psfile.ps

gmt psxy gmt_obs_skks_good_new.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W1.6p,20/20/20,1.6_2:0p -K -O >> $psfile.ps

endif

# -----------------------------------------------------------------------------------------------------------------
# 8. Selected individual splits, delay-time scale, no-measurement symbol
# -----------------------------------------------------------------------------------------------------------------

gmt psxy gmt_obs_sks_fair_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,$orange -K -O >> $psfile.ps
gmt psxy gmt_obs_skks_fair_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,$orange -K -O >> $psfile.ps

gmt psxy gmt_obs_sks_good_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,white -K -O >> $psfile.ps
gmt psxy gmt_obs_skks_good_new_copy.txt -R$R -J$proj -SV0.0c+e -i0,1,2,3+s$tscale -W2.7p,white -K -O >> $psfile.ps

echo "-88 -3 90 0.20" | gmt psxy -R$R -J$proj -SV0.0c+e+jc -i0,1,2,3+s$tscale -W2.25p,white -K -O >> $psfile.ps
echo "-88 -3 1 s" | gmt pstext -R$R -J$proj -D0.14i/0i -F+f14p,Helvetica,white+jML -K -O >> $psfile.ps

gmt psxy unreliablemeasurement.txt -J$proj -R$R -Sc0.14 -G150/150/150 -Wthinner,0 -K -O >> $psfile.ps
gmt psxy unreliablemeasurement.txt -J$proj -R$R -Sc0.070 -G255/255/0 -Wthinner,0 -K -O >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# 9. Local hotspot-frame directions (Figure 3 only)
# -----------------------------------------------------------------------------------------------------------------

if ($figure == 3) then

awk 'NR > 1 && NF >= 4 {az = atan2($3,$4)*180/atan2(0,-1); if (az < 0) az += 360; print $1, $2, az, "0.20i"}' midpoint_cocosplate_hotspotframe.txt >! cocos_hotspot_ticks.xy
awk 'NR > 1 && NF >= 4 {az = atan2($3,$4)*180/atan2(0,-1); if (az < 0) az += 360; print $1, $2, az, "0.20i"}' midpoint_nazcaplate_hotspotframe.txt >! nazca_hotspot_ticks.xy
gmt psxy cocos_hotspot_ticks.xy -R$R -J$proj -SV0.01i+jc -W1.2p,black -O -K >> $psfile.ps
gmt psxy nazca_hotspot_ticks.xy -R$R -J$proj -SV0.01i+jc -W1.2p,black -O -K >> $psfile.ps

endif

# -----------------------------------------------------------------------------------------------------------------
# 10. Map frame and legend: finalize PostScript correctly in both cases
# -----------------------------------------------------------------------------------------------------------------

if ($figure == 1 || $figure == 2) then

    gmt psbasemap -R$R -J$proj -B$Btop -O -K >> $psfile.ps
    gmt gmtset FONT_ANNOT_PRIMARY 10.0p,Helvetica,black
    gmt pslegend legend.txt -R$R -J$proj -DjBL+jBL+o0.06i/0.06i+w1.5i+l0.9 -F+g220/220/220+p0.5p,black+c0.03i -O >> $psfile.ps
else
    gmt psbasemap -R$R -J$proj -B$Btop -O >> $psfile.ps

endif

# -----------------------------------------------------------------------------------------------------------------
# 11. Exports...
# -----------------------------------------------------------------------------------------------------------------
gmt psconvert $psfile.ps -Tf -A -E300
gmt psconvert $psfile.ps -Tg -A -E300
