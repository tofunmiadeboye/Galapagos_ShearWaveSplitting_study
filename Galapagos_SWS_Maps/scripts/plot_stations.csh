#!/bin/csh -ef

# -----------------------------------------------------------------------------------------------------------------
# GMT station-number map: GMRT bathymetric elevation and shaded relief,
# Ridge axis, absolute plate motion, and labeled stations only.
# -----------------------------------------------------------------------------------------------------------------

gmt gmtset MAP_FRAME_WIDTH 3p
gmt gmtset MAP_TICK_LENGTH_PRIMARY 2p/1p
gmt gmtset PS_PAGE_ORIENTATION portrait PROJ_LENGTH_UNIT inch
gmt gmtset FORMAT_GEO_MAP D FORMAT_FLOAT_MAP %.0f FORMAT_FLOAT_OUT %.12g FONT_HEADING 11
gmt gmtset MAP_ANNOT_OFFSET_PRIMARY 3p MAP_ANNOT_OFFSET_SECONDARY 3p
gmt gmtset MAP_FRAME_PEN thin,black MAP_DEFAULT_PEN thin,black
set psfile = Station_numbers
set R = "-97/-87.3/-3.3/4"
set proj = M6.0i

# -----------------------------------------------------------------------------------------------------------------
# Working grid is already in kilometers.
# -----------------------------------------------------------------------------------------------------------------

set grdfile = GMRTv4_5_0_200m.nc
set bathgrid = $grdfile
set bathcpt = bathymetry.cpt
/bin/rm -f $psfile.ps $psfile.pdf $psfile.png

# -----------------------------------------------------------------------------------------------------------------
# Error Message for Missing Files......
# -----------------------------------------------------------------------------------------------------------------

foreach required_file ($grdfile Sinton_axis.xy MARINE_iguana.txt gmt_landvectors.txt landstation_null.txt SF_age_smooth15.nc GSC_pseudofaults.xy)
    if (! -e $required_file) then
        echo "Missing required file: $required_file"
        exit 1
    endif
end

# -----------------------------------------------------------------------------------------------------------------
# Bathymetric color palette: -4 km to +1 km, Shaded relief calculated from the bathymetric elevation grid
# -----------------------------------------------------------------------------------------------------------------

gmt makecpt -Coleron -T-4/1/0.25 -Z >! $bathcpt
gmt grdgradient $bathgrid -Ggradient_bathymetry.nc -A315 -Nt0.7 -V
gmt grdimage $bathgrid -R$R -J$proj -X0.75 -Y3 -C$bathcpt -Igradient_bathymetry.nc -t40 -E600 -P -K >! $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# Bathymetric elevation scale
# -----------------------------------------------------------------------------------------------------------------

gmt gmtset FONT_ANNOT_PRIMARY 10.0p,Helvetica,black
gmt gmtset FONT_LABEL 12p,Helvetica-Bold,black

# -----------------------------------------------------------------------------------------------------------------
# Coast, Ridge axis: black dashed line with a narrow white underlay
# -----------------------------------------------------------------------------------------------------------------
gmt pscoast -J$proj -R$R -W0.6p,black -Dh -O -K >> $psfile.ps
gmt psxy Sinton_axis.xy -J$proj -R$R -W2.4p,white,6_3:0p -K -O >> $psfile.ps
gmt psxy Sinton_axis.xy -J$proj -R$R -W1.3p,black,6_3:0p -K -O >> $psfile.ps

# Seafloor-age isochrons and pseudofaults of the westward-propagating GSC
# Isochrons are thin gray dashed lines so they cannot be confused with the thick black dashed GSC.
gmt grdcontour SF_age_smooth15.nc -R$R -J$proj -C2.5 -L0.5/17.5 "-A5+f7p,Helvetica-Bold,15/35/70+ap+gwhite+c0.03i+u Ma" -Wc0.6p,80/80/80,4_3:0p -Wa0.65p,80/80/80,4_3:0p -Gl-88.4/-3.1/-88.4/3.7 -O -K >> $psfile.ps
gmt psxy GSC_pseudofaults.xy -J$proj -R$R -W1.2p,white -K -O >> $psfile.ps
gmt psxy GSC_pseudofaults.xy -J$proj -R$R -W0.8p,94/60/153 -K -O >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# Optional Elevation Color bar if needed (drawn after the isochrons so its box covers them).
# -----------------------------------------------------------------------------------------------------------------
gmt psscale -R$R -J$proj -C$bathcpt -DjTR+w1.4i/0.09i+h+o0.20i/0.20i -F+gwhite+p0.6p,black+c0.08i -Bxa1f0.5+l"Elevation (km)" -O -K >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
#........................Absolute plate motion: HS2-NUVEL1A, hotspot frame.................... 
# -----------------------------------------------------------------------------------------------------------------

# Nazca Plate APM: 34.14 mm/yr; arrow length is 0.30 inches
echo "-95.80 1.80 95.61 0.30i" | gmt psxy -R$R -J$proj -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps
# Cocos Plate APM: 58.42 mm/yr; arrow length 0.513 inches
echo "-95.80 2.60 40.16 0.513i" | gmt psxy -R$R -J$proj  -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps
# Plate names beside the APM arrow tails
gmt pstext -R$R -J$proj -F+f10p,Helvetica-Bold,black+jRM -D-0.04i/0 -Gwhite@30 -C0.02i -K -O >> $psfile.ps << EOF
-95.80 2.60 COCOS
-95.80 1.80 NAZCA
EOF

# -----------------------------------------------------------------------------------------------------------------
# OBS stations: MARINE_iguana.txt columns are longitude, latitude, and station_ID
# -----------------------------------------------------------------------------------------------------------------

gmt psxy MARINE_iguana.txt -J$proj -R$R -Sc0.12i -G240/200/0 -W0.8p,black -O -K >> $psfile.ps
gmt pstext MARINE_iguana.txt -J$proj -R$R -F+f6.3p,Helvetica-Bold,black+jBL -D0.05i/0.03i -Gwhite@25 -C0.01i -O -K >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# Land stations: use only longitude and latitude (columns 1 and 2).
# Columns 3 and 4 in gmt_landvectors.txt are measurement values, not station names, so no text labels are drawn from this file.
# -----------------------------------------------------------------------------------------------------------------

gmt psxy gmt_landvectors.txt -J$proj -R$R -St0.14i -G230/90/0 -W0.9p,black -O -K >> $psfile.ps
gmt psxy landstation_null.txt -J$proj -R$R -St0.14i -G230/90/0 -W0.9p,black -O -K >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# Galápagos plume: center of transition-zone thinning at 91.7°W, 0.7°S (±0.8°), ~100 km radius [Hooft et al., 2003]
# Only the dashed outline is drawn (no star or label).
# -SE- takes the circle diameter in km (200 km = 100 km radius).
# -----------------------------------------------------------------------------------------------------------------

set plume_lon = -91.7
set plume_lat = -0.7
echo "$plume_lon $plume_lat 200" | gmt psxy -J$proj -R$R -SE- -W1.0p,200/0/0,6_3:0p -O -K >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# MAP Frame!...
# -----------------------------------------------------------------------------------------------------------------
gmt psbasemap -R$R -J$proj -Bpa1f0SWen -O -K >> $psfile.ps

gmt pslegend -R$R -J$proj -DjBL+jBL+o0.05i/0.05i+w1.00i+l1.0 -F+g220/220/220+p0.5p,black+c0.01i -O >> $psfile.ps << EOF
S 0.04i c 0.09i 240/200/0 0.8p,black 0.15i OBS
G 0.028i
S 0.04i t 0.10i 230/90/0 0.8p,black 0.15i Land station
EOF

# ------------------------------------------------------------
# Export PDF and PNG
# ------------------------------------------------------------
gmt psconvert $psfile.ps -Tf -A -E600
gmt psconvert $psfile.ps -Tg -A -E600
