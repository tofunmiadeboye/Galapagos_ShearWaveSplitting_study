%% ================================================================
%  step1_export_event_data.m
%
%  Selects the candidate teleseismic events from the Global CMT
%  catalog, matches the events that produced shear-wave splitting
%  measurements (splits or nulls), and exports the plain-text files
%  read by the plotting scripts:
%
%    data/station.txt              array centroid (lon, lat)
%    data/candidates.txt           candidate events (lon, lat)
%    data/raypaths_candidates.txt  great-circle paths, event -> centroid
%    data/map_measurements.txt     measured events (lon, lat, depth, size)
%    data/baz_all.txt              back-azimuths of all candidate events
%    data/baz_splits.txt           back-azimuths of all split measurements
%    data/baz_nulls.txt            back-azimuths of all null measurements
%    data/fastdir_splits.txt       fast directions of all split measurements
%
%  Run this first, then step2_make_rose_data.py, step3_plot_event_map.sh
%  and step4_plot_rose_diagrams.sh.
%% ================================================================
clc; clear;

%% Input and output locations (relative to this script)
here    = fileparts(mfilename('fullpath'));
cmtFile = fullfile(here, 'input', 'harvardCMT.mat');
xlsFile = fullfile(here, 'input', 'splitting_results.xlsx');
outDir  = fullfile(here, 'data');
if ~exist(outDir, 'dir'); mkdir(outDir); end

%% Event selection criteria
startDate = datenum(2023, 3, 23);   % deployment period
endDate   = datenum(2024, 7,  4);
minMw     = 6.0;    maxMw    = 10.0;
minDist   = 85;     maxDist  = 150;    % epicentral distance (deg)
minDepth  = 0;      maxDepth = 1000;   % km

%% 1) Load splitting results
% Header and data rows are given explicitly so that any notes typed to
% the right of the table do not disturb the header detection
opts = detectImportOptions(xlsFile, 'Sheet', 1, 'VariableNamingRule', 'preserve', ...
    'VariableNamesRange', 'A1', 'DataRange', 'A2');
opts = setvartype(opts, {'Date','Manual'}, 'char');
T = readtable(xlsFile, opts);
T = standardizeMissing(T, 65535);      % 65535 = SplitLab "no value" flag
Q = strtrim(T.Manual);

splitRows = strcmp(Q,'Good')     | strcmp(Q,'Fair');
nullRows  = ismember(Q, {'Null','GoodNull','FairNull'});

% One row per event: an event recorded at several stations is counted once
evtID = strcat(string(T.Date), '_', string(T.JulianDay));
[~, ia_s] = unique(evtID(splitRows), 'stable');
[~, ia_n] = unique(evtID(nullRows),  'stable');
splIdx = find(splitRows); splIdx = splIdx(ia_s);
nulIdx = find(nullRows);  nulIdx = nulIdx(ia_n);

% Array centroid, used as the reference point for the map and ray paths
[~, ia] = unique(T.Station);
stnLat = T.('Station Lat')(ia);
stnLon = T.('Station Lon')(ia);
refLat = mean(stnLat);
refLon = mean(stnLon);

%% 2) Load CMT catalog and select candidate events
load(cmtFile, 'cmt')
cmtDay  = datetime(double(cmt.year), double(cmt.month), double(cmt.day));
cmtDate = datenum(cmtDay);
inDate  = cmtDate >= startDate & cmtDate <= endDate;
inMw    = cmt.Mw >= minMw & cmt.Mw <= maxMw;
inDepth = cmt.depth >= minDepth & cmt.depth <= maxDepth;
idx     = find(inDate & inMw & inDepth);

% Keep events within the distance range of at least one station
inDist = false(size(idx));
for s = 1:length(stnLat)
    d = gcdist(stnLat(s), stnLon(s), cmt.lat(idx), cmt.long(idx));
    inDist = inDist | (d >= minDist & d <= maxDist);
end
candIdx  = idx(inDist);
candBazi = backazimuth(refLat, refLon, cmt.lat(candIdx), cmt.long(candIdx));

%% 3) Match measured events to the CMT catalog (location, depth, Mw)
evtDay = dateshift(datetime(T.Date, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss'), 'start', 'day');
[splLon, splLat, splDepth, splMw] = matchToCMT(T, splIdx, evtDay, cmt, cmtDay);
[nulLon, nulLat, nulDepth, nulMw] = matchToCMT(T, nulIdx, evtDay, cmt, cmtDay);
fprintf('Matched %d / %d split events and %d / %d null events to the CMT catalog\n', ...
    numel(splLon), numel(splIdx), numel(nulLon), numel(nulIdx))

%% 4) Export for the event map
writematrix([refLon, refLat], fullfile(outDir,'station.txt'), 'Delimiter','tab')
writematrix([cmt.long(candIdx), cmt.lat(candIdx)], fullfile(outDir,'candidates.txt'), 'Delimiter','tab')
writeRayPaths(cmt.long(candIdx), cmt.lat(candIdx), refLon, refLat, fullfile(outDir,'raypaths_candidates.txt'))

% Any event with a measurement (split or null): lon, lat, depth (km), symbol size (cm)
writematrix([ [splLon; nulLon], [splLat; nulLat], [splDepth; nulDepth], ...
              [magToSize(splMw); magToSize(nulMw)] ], ...
    fullfile(outDir,'map_measurements.txt'), 'Delimiter','tab')

%% 5) Export for the rose diagrams
% Panels c-e use every station-event measurement (no per-event dedup):
% the split/null outcome and the fast direction vary from station to
% station for the same event. The map (above) still shows each event once.
allSplIdx = find(splitRows);
allNulIdx = find(nullRows);
writematrix(mod(candBazi, 360),                   fullfile(outDir,'baz_all.txt'))
writematrix(mod(T.Backazimuth(allSplIdx), 360),   fullfile(outDir,'baz_splits.txt'))
writematrix(mod(T.Backazimuth(allNulIdx), 360),   fullfile(outDir,'baz_nulls.txt'))
% Fast direction from the eigenvalue method (PhiEV), the value reported
% in Table 1 (PhiSC is the Silver & Chan minimum-energy estimate)
writematrix(mod(T.PhiEV_strike(allSplIdx), 180),  fullfile(outDir,'fastdir_splits.txt'))

fprintf('Exported %d candidates; map: %d split events, %d null events; rose: %d split, %d null measurements -> %s\n', ...
    numel(candIdx), numel(splIdx), numel(nulIdx), numel(allSplIdx), numel(allNulIdx), outDir)


%% ---- local functions ----
function [lon, lat, depth, Mw] = matchToCMT(T, rows, evtDay, cmt, cmtDay)
    % For each measured event, take the CMT event on the same day that
    % is closest to the location stored with the measurement
    lon = []; lat = []; depth = []; Mw = [];
    for k = 1:length(rows)
        row = rows(k);
        sameDay = find(cmtDay == evtDay(row));
        if isempty(sameDay), continue; end
        d = gcdist(T.Lat(row), T.Long(row), cmt.lat(sameDay), cmt.long(sameDay));
        [~, j] = min(d);
        best = sameDay(j);

        lon(end+1,1)   = cmt.long(best);  %#ok<AGROW>
        lat(end+1,1)   = cmt.lat(best);   %#ok<AGROW>
        depth(end+1,1) = cmt.depth(best); %#ok<AGROW>
        Mw(end+1,1)    = cmt.Mw(best);    %#ok<AGROW>
    end
end

function sz = magToSize(Mw)
    % Linear Mw -> symbol-diameter (cm) map for GMT -Sc, clipped to range
    mwLo = 6.0;  mwHi = 9.0;
    szLo = 0.15; szHi = 0.90;
    sz = szLo + (Mw - mwLo)/(mwHi - mwLo) * (szHi - szLo);
    sz = min(max(sz, szLo), szHi);
end

function d = gcdist(lat1, lon1, lat2, lon2)
    % Great-circle distance in degrees
    lat1=deg2rad(lat1); lon1=deg2rad(lon1); lat2=deg2rad(lat2); lon2=deg2rad(lon2);
    d = acosd(max(-1, min(1, sin(lat1).*sin(lat2) + cos(lat1).*cos(lat2).*cos(lon2-lon1))));
end

function baz = backazimuth(lat1, lon1, lat2, lon2)
    % Azimuth from point 1 (station) to point 2 (event), degrees from north
    lat1=deg2rad(lat1); lon1=deg2rad(lon1); lat2=deg2rad(lat2); lon2=deg2rad(lon2);
    dlon = lon2-lon1;
    x = sin(dlon).*cos(lat2);
    y = cos(lat1).*sin(lat2) - sin(lat1).*cos(lat2).*cos(dlon);
    baz = mod(rad2deg(atan2(x,y))+360, 360);
end

function writeRayPaths(evLon, evLat, stLon, stLat, outFile)
    % Great-circle path from the station to each event, as GMT multisegment
    fid = fopen(outFile, 'w');
    for k = 1:length(evLon)
        lat1 = deg2rad(stLat); lon1 = deg2rad(stLon);
        lat2 = deg2rad(evLat(k)); lon2 = deg2rad(evLon(k));
        d = acos(max(-1,min(1, sin(lat1)*sin(lat2) + cos(lat1)*cos(lat2)*cos(lon2-lon1))));
        n = 50;
        fprintf(fid, '>\n');
        for i = 0:n
            f = i/n;
            A = sin((1-f)*d)/sin(d);
            B = sin(f*d)/sin(d);
            x = A*cos(lat1)*cos(lon1) + B*cos(lat2)*cos(lon2);
            y = A*cos(lat1)*sin(lon1) + B*cos(lat2)*sin(lon2);
            z = A*sin(lat1) + B*sin(lat2);
            lati = atan2d(z, sqrt(x^2+y^2));
            loni = atan2d(y, x);
            fprintf(fid, '%.4f\t%.4f\n', loni, lati);
        end
    end
    fclose(fid);
end
