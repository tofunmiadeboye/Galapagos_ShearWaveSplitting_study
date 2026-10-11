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

foreach required_file ($grdfile Sinton_axis.xy MARINE_iguana.txt gmt_landvectors.txt landstation_null.txt)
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
# Optional Elevation Color bar if needed.
# -----------------------------------------------------------------------------------------------------------------
gmt psscale -R$R -J$proj -C$bathcpt -DjTR+w1.4i/0.09i+h+o0.20i/0.20i -F+gwhite+p0.6p,black+c0.08i -Bxa1f0.5+l"Elevation (km)" -O -K >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
# Coast, Ridge axis: black dashed line with a narrow white underlay
# -----------------------------------------------------------------------------------------------------------------
gmt pscoast -J$proj -R$R -W0.6p,black -Dh -O -K >> $psfile.ps
gmt psxy Sinton_axis.xy -J$proj -R$R -W2.4p,white,6_3:0p -K -O >> $psfile.ps
gmt psxy Sinton_axis.xy -J$proj -R$R -W1.3p,black,6_3:0p -K -O >> $psfile.ps

# -----------------------------------------------------------------------------------------------------------------
#........................Absolute plate motion: HS2-NUVEL1A, hotspot frame.................... 
# -----------------------------------------------------------------------------------------------------------------

# Nazca Plate APM: 34.14 mm/yr; arrow length is 0.30 inches
echo "-95.80 1.80 95.61 0.30i" | gmt psxy -R$R -J$proj -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps
# Cocos Plate APM: 58.42 mm/yr; arrow length 0.513 inches
echo "-95.80 2.60 40.16 0.513i" | gmt psxy -R$R -J$proj  -SV0.5c+e -Gblack -W2.5p,black -K -O >> $psfile.ps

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
