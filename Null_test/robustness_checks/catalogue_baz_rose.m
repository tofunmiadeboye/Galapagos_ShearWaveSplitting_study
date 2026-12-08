% catalogue_baz_rose.m
%
% Quality check for Test 3: rose diagrams of the back-azimuths (BAZ) of
% the Global CMT catalogue events that the test draws from, at a few
% stations. Events are selected exactly as in split_catalogue_test3.m and
% null_catalogue_test3.m:
%   - Mw >= 6.0 (Global CMT catalogue, catalogue_cmt.txt)
%   - epicentral distance within the range of Table 1 (88-142 deg)
%   - origin time while the station was recording
%   - BAZ computed from the station location
% Light bars: all such events (any BAZ). Dark bars: those inside the BAZ
% window of Table 1 (245-325 deg), i.e. the events the random draws use.
% With showOverlays = true the plot also shows the station's Table 1
% measurements (blue dots = splits, red squares = nulls), the reference
% fast direction (solid line) and slow direction (dashed line), and the
% reference fast direction in the title.
%
% Run from the robustness_checks folder. Base MATLAB only.
%
% Written by Claude Opus 5.5 12/4/2026

clear; clc;

%% User settings
Stations   = {'G01', 'G17', 'G31'};     % stations to plot
binWidth   = 10;                         % rose bin width (deg)
showOverlays = false;                    % true: add splits/nulls, fast/slow axes, phi_ref, legend
d0         = '..';                       % folder with the input files
fCatalogue = fullfile(d0, 'catalogue_cmt.txt');
fTable1    = fullfile(d0, 'table1.txt');
fStations  = fullfile(d0, 'stations.txt');
fTable2    = fullfile(d0, 'table2_stacked.txt');
fOut       = fullfile(d0, 'figures', 'qc_catalogue_baz_rose.png');

%% Read Table 1
L = readLines(fTable1);  n = numel(L);
T1.sta = cell(n,1); T1.baz = nan(n,1); T1.dist = nan(n,1);
T1.phi = nan(n,1);  T1.isNull = false(n,1);
for i = 1:n
    t = strsplit(strtrim(L{i}));
    T1.sta{i} = t{1};
    T1.baz(i) = str2double(t{7});  T1.dist(i) = str2double(t{8});
    T1.isNull(i) = strcmpi(t{end}, 'Null');
    if ~T1.isNull(i), T1.phi(i) = str2double(t{13}); end
end
distMin = min(T1.dist); distMax = max(T1.dist);
bazMin  = min(T1.baz);  bazMax  = max(T1.baz);

%% Read stations
L = readLines(fStations);
ST.sta = {}; ST.lat = []; ST.lon = []; ST.tOn = []; ST.tOff = [];
for i = 1:numel(L)
    t = strsplit(strtrim(L{i}));
    if numel(t) < 9 || isnan(str2double(t{1})), continue; end
    ST.sta{end+1,1} = sprintf('G%02d', str2double(t{1}));
    ST.lat(end+1,1) = str2double(t{4});  ST.lon(end+1,1) = str2double(t{5});
    ST.tOn(end+1,1) = datenum(t{7}, 'mm/dd/yy');
    if strcmpi(t{9}, 'NOT'), ST.tOff(end+1,1) = NaN;
    else, ST.tOff(end+1,1) = datenum(t{9}, 'mm/dd/yy'); end
end

%% Read stacked fast directions (Table S2)
L = readLines(fTable2);
S2.sta = cell(numel(L),1); S2.phi = nan(numel(L),1);
for i = 1:numel(L)
    t = strsplit(strtrim(L{i}));
    S2.sta{i} = t{1};  S2.phi(i) = str2double(t{2});
end

%% Read catalogue
L = readLines(fCatalogue);  nc = numel(L);
C.t = nan(nc,1); C.lat = nan(nc,1); C.lon = nan(nc,1);
for i = 1:nc
    t = strsplit(strtrim(L{i}));
    C.t(i) = datenum(t{2}, 'yyyy-mm-dd');
    C.lat(i) = str2double(t{5});  C.lon(i) = str2double(t{6});
end

%% Plot
figure('Color', 'w', 'Position', [50 50 1500 400 + 70*showOverlays]);
edges = deg2rad(0:binWidth:360);
for s = 1:numel(Stations)
    sta = Stations{s};
    j = find(strcmp(ST.sta, sta));
    [d, b] = distBaz(ST.lat(j), ST.lon(j), C.lat, C.lon);
    inDist = d >= distMin & d <= distMax & C.t > ST.tOn(j) & C.t < ST.tOff(j);
    inWin  = inDist & b >= bazMin & b <= bazMax;

    % reference fast direction: stacked (Table S2) or the only split
    iS = strcmp(T1.sta, sta) & ~T1.isNull;
    iN = strcmp(T1.sta, sta) &  T1.isNull;
    k = find(strcmp(S2.sta, sta));
    if ~isempty(k), phiRef = S2.phi(k); src = 'stacked';
    else, phiRef = T1.phi(find(iS, 1)); src = 'single split'; end

    pax = subplot(1, numel(Stations), s, polaraxes);
    polarhistogram(pax, deg2rad(b(inDist)), edges, 'FaceColor', [0.85 0.85 0.85], ...
        'EdgeColor', 'w');
    hold(pax, 'on');
    polarhistogram(pax, deg2rad(b(inWin)), edges, 'FaceColor', [0.45 0.45 0.45], ...
        'EdgeColor', 'w');
    rMax = max(histcounts(b(inDist), 0:binWidth:360));
    rDot = rMax * 1.12;  rlim(pax, [0 rMax * (1 + 0.2*showOverlays)]);

    if showOverlays
    % fast (solid) and slow (dashed) axes through the centre
    for a = [0 180], polarplot(pax, deg2rad(phiRef + a) * [1 1], [0 rMax*1.2], 'k-', 'LineWidth', 1.5); end
    for a = [90 270], polarplot(pax, deg2rad(phiRef + a) * [1 1], [0 rMax*1.2], 'k--', 'LineWidth', 1); end

    h1 = polarplot(pax, deg2rad(T1.baz(iS)), rDot * ones(sum(iS),1), 'o', ...
        'MarkerSize', 9, 'MarkerFaceColor', [0.05 0.37 0.55], 'MarkerEdgeColor', 'k');
    h2 = polarplot(pax, deg2rad(T1.baz(iN)), rDot * ones(sum(iN),1), 's', ...
        'MarkerSize', 9, 'MarkerFaceColor', [0.80 0.20 0.15], 'MarkerEdgeColor', 'k');
    end

    pax.ThetaZeroLocation = 'top';  pax.ThetaDir = 'clockwise';
    pax.FontSize = 13;
    if showOverlays
        title(pax, sprintf('%s:  %d events\n\\phi_{ref} = %.0f\\circ (%s)', ...
            sta, sum(inDist), phiRef, src), 'FontSize', 14);
    else
        title(pax, sprintf('%s:  %d events', sta, sum(inDist)), 'FontSize', 14);
    end
    fprintf('%s: %3d catalogue events at %.0f-%.0f deg, %3d in BAZ %.0f-%.0f; %d splits, %d nulls; phi_ref %.0f (%s)\n', ...
        sta, sum(inDist), distMin, distMax, sum(inWin), bazMin, bazMax, sum(iS), sum(iN), phiRef, src);
end
if showOverlays
    lg = legend([h1 h2], {'Splits (Table 1)', 'Nulls (Table 1)'}, 'Orientation', 'horizontal', ...
        'FontSize', 13);
    lg.Position(1:2) = [0.5 - lg.Position(3)/2, 0.02];
end
exportgraphics(gcf, fOut, 'Resolution', 250);
fprintf('Saved %s\n', fOut);

%% ------------------------------------------------------------------------
function L = readLines(fname)
txt = fileread(fname);
L = regexp(txt, '\r?\n', 'split');
L = L(~cellfun(@(x) isempty(strtrim(x)), L));
end

function [d, baz] = distBaz(sLat, sLon, eLat, eLon)
% Great-circle distance (deg) and back-azimuth (deg, station to event)
la1 = deg2rad(sLat); lo1 = deg2rad(sLon);
la2 = deg2rad(eLat); lo2 = deg2rad(eLon);
c = sin(la1).*sin(la2) + cos(la1).*cos(la2).*cos(lo2 - lo1);
d = rad2deg(acos(min(max(c, -1), 1)));
baz = mod(rad2deg(atan2(sin(lo2 - lo1).*cos(la2), ...
      cos(la1).*sin(la2) - sin(la1).*cos(la2).*cos(lo2 - lo1))), 360);
end
