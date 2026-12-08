%% ================================================================
%  plot_event_histograms.m
%
%  Supplementary Figure 1: four-panel histogram of the candidate
%  teleseismic earthquakes and of those that gave an accepted SKS/SKKS
%  splitting result, against (a) depth, (b) magnitude, (c) back-azimuth
%  and (d) epicentral distance.
%
%  Counting rules
%    (a) depth and (b) magnitude are properties of the EARTHQUAKE.
%        Each candidate earthquake is counted once. An earthquake counts
%        as having a result if it gave at least one accepted split or
%        null at any station; it is shown as "split" if any station gave
%        a split, otherwise as "null only".
%    (c) back-azimuth and (d) epicentral distance differ between
%        stations, so the unit is the STATION-EARTHQUAKE PAIR. Candidate
%        pairs are every candidate earthquake paired with every station
%        that was deployed at the time and lay 85-150 deg from it. Result
%        pairs are those with an accepted split or null (a pair with
%        both an SKS and an SKKS result is counted once, as a split if
%        either phase was split). Each pair uses its own station's
%        back-azimuth and distance.
%    The red line is (results) / (candidates) in each bin, so in every
%    panel the numerator is a subset of the denominator.
%
%  Inputs:  input/harvardCMT.mat          Global CMT catalogue
%           input/splitting_results.xlsx  accepted splits and nulls
%           input/station_deployments.txt station locations and
%                                         deployment/recovery dates
%  Output:  figures/event_histograms.pdf
%% ================================================================
clc; clear;

%% Input and output locations (relative to this script)
here    = fileparts(mfilename('fullpath'));
cmtFile = fullfile(here, 'input', 'harvardCMT.mat');
xlsFile = fullfile(here, 'input', 'splitting_results.xlsx');
stnFile = fullfile(here, 'input', 'station_deployments.txt');
figDir  = fullfile(here, 'figures');
if ~exist(figDir, 'dir'); mkdir(figDir); end

%% Event selection criteria
startDate = datenum(2023, 3, 23);   % deployment period
endDate   = datenum(2024, 7,  4);
minMw     = 6.0;    maxMw    = 10.0;
minDist   = 85;     maxDist  = 150;    % epicentral distance (deg)
minDepth  = 0;      maxDepth = 1000;   % km

%% Font size (axis labels, tick labels and legend); panel letters are 3 pt larger
fontSize = 13;

%% Histogram bin edges
depthBins = 0   : 50  : 700;
magBins   = 5.5 : 0.5 : 8.5;
baziBins  = 0   : 20  : 360;
distBins  = 80  : 5   : 155;

%% 1) Stations: location and recording period
% Line format: num type ID lat lon depth mm/dd/yy hh:mm:ss mm/dd/yy hh:mm:ss
% (or "NOT RECOVERED", in which case the station has no data)
L = regexp(fileread(stnFile), '\r?\n', 'split');
stn = struct('code', {}, 'lat', {}, 'lon', {}, 'tOn', {}, 'tOff', {});
for i = 1:numel(L)
    t = strsplit(strtrim(L{i}));
    if numel(t) < 9 || isnan(str2double(t{1})) || strcmpi(t{9}, 'NOT'), continue; end
    stn(end+1) = struct('code', sprintf('G%02d', str2double(t{1})), ...
        'lat', str2double(t{4}), 'lon', str2double(t{5}), ...
        'tOn', datenum(t{7}, 'mm/dd/yy'), 'tOff', datenum(t{9}, 'mm/dd/yy')); %#ok<SAGROW>
end
nStn = numel(stn);
fprintf('Recovered stations: %d\n', nStn)

%% 2) Candidate earthquakes from the CMT catalogue
load(cmtFile, 'cmt')
cmtDate = datenum(double(cmt.year), double(cmt.month), double(cmt.day));
idx = find(cmtDate >= startDate & cmtDate <= endDate & ...
           cmt.Mw >= minMw & cmt.Mw <= maxMw & ...
           cmt.depth >= minDepth & cmt.depth <= maxDepth);

% Distance and back-azimuth from every station to every event, and
% whether the station was deployed when the event occurred
D = nan(numel(idx), nStn);  B = nan(numel(idx), nStn);  rec = false(numel(idx), nStn);
for s = 1:nStn
    D(:,s)   = gcdist(stn(s).lat, stn(s).lon, cmt.lat(idx), cmt.long(idx));
    B(:,s)   = backazimuth(stn(s).lat, stn(s).lon, cmt.lat(idx), cmt.long(idx));
    rec(:,s) = cmtDate(idx) >= stn(s).tOn & cmtDate(idx) <= stn(s).tOff;
end
pairOK = rec & D >= minDist & D <= maxDist;     % candidate station-event pairs
isCand = any(pairOK, 2);                        % candidate earthquakes
candIdx = idx(isCand);  D = D(isCand,:);  B = B(isCand,:);  pairOK = pairOK(isCand,:);
nEv = numel(candIdx);
fprintf('Candidate earthquakes: %d; candidate station-earthquake pairs: %d\n', nEv, nnz(pairOK))

%% 3) Accepted results: match each measurement to a candidate earthquake
T = readtable(xlsFile, 'VariableNamingRule', 'preserve', ...
    'ReadVariableNames', true, 'VariableNamesRange', 'A1', 'DataRange', 'A2');
Q = strtrim(string(T.Manual));
isSplitRow = Q == "Good" | Q == "Fair";
isNullRow  = ismember(Q, ["Null", "GoodNull", "FairNull"]);
rows = find(isSplitRow | isNullRow);

if isdatetime(T.Date), dt = T.Date; else
    dt = datetime(string(T.Date), 'InputFormat', 'dd-MMM-yyyy HH:mm:ss'); end
mDay = datenum(dateshift(dt, 'start', 'day'));
candDay = cmtDate(candIdx);

% pairRes(e,s): 0 = no result, 1 = null, 2 = split (split wins if both)
pairRes = zeros(nEv, nStn);
for r = rows'
    e = find(candDay == mDay(r));
    if isempty(e)
        error('Row %d (%s): no candidate earthquake on that day', r, string(T.Date(r)));
    end
    [dmin, j] = min(gcdist(T.Lat(r), T.Long(r), cmt.lat(candIdx(e)), cmt.long(candIdx(e))));
    if dmin > 2
        error('Row %d: nearest candidate is %.1f deg from the recorded location', r, dmin);
    end
    e = e(j);
    s = find(strcmp({stn.code}, T.Station{r}));
    if isempty(s) || ~pairOK(e, s)
        error('Row %d (%s): station-event pair is not a candidate pair', r, T.Station{r});
    end
    pairRes(e, s) = max(pairRes(e, s), 1 + isSplitRow(r));
end
evRes = max(pairRes, [], 2);     % per earthquake: 2 any split, 1 null only, 0 none
fprintf('Measurements: %d rows -> %d result pairs (%d split, %d null)\n', numel(rows), ...
    nnz(pairRes), nnz(pairRes == 2), nnz(pairRes == 1))
fprintf('Earthquakes with a result: %d (%d with a split, %d with nulls only)\n', ...
    nnz(evRes), nnz(evRes == 2), nnz(evRes == 1))

%% 4) Values for each panel
% earthquake panels: CMT depth and magnitude of every candidate
evDepth = cmt.depth(candIdx);  evMw = cmt.Mw(candIdx);
% pair panels: back-azimuth and distance of every candidate pair
pB = B(pairOK);  pD = D(pairOK);  pR = pairRes(pairOK);

% each row: values, result code, bin edges, x label, y label, panel letter, legend labels
panels = {
    evDepth, evRes, depthBins, 'Depth (km)',              'Earthquakes',                 '(a)'
    evMw,    evRes, magBins,   'Magnitude (M_w)',         'Earthquakes',                 '(b)'
    pB,      pR,    baziBins,  'Back-azimuth (°)',        'Station–earthquake pairs',    '(c)'
    pD,      pR,    distBins,  'Epicentral distance (°)', 'Station–earthquake pairs',    '(d)'
};

%% 5) Plot
fig = figure('Position', [100 80 1100 820]);
for p = 1:4
    [v, res, edges] = panels{p, 1:3};
    nSpl = histcounts(v(res == 2), edges);
    nNul = histcounts(v(res == 1), edges);
    nAll = histcounts(v, edges);
    frac = nan(size(nAll));  ok = nAll > 0;
    frac(ok) = (nSpl(ok) + nNul(ok)) ./ nAll(ok);
    ctrs = edges(1:end-1) + diff(edges)/2;

    ax = subplot(2, 2, p);
    yyaxis left
    logY = p >= 3;          % pair panels: candidates (~1000) and results (~1-60) differ a lot
    base = 0;  if logY, base = 0.5; end
    b = bar(ctrs, [nNul(:), nSpl(:)], 'stacked', 'BarWidth', 1, 'EdgeColor', 'none', 'BaseValue', base);
    b(1).FaceColor = [0.40 0.40 0.40];   % gray: null only / null pairs
    b(2).FaceColor = [0.20 0.45 0.80];   % blue: split
    hold on
    hEvt = plot(ctrs, nAll, '-o', 'Color', [0.93 0.69 0.13], 'LineWidth', 1.8, ...
        'MarkerFaceColor', [0.93 0.69 0.13], 'MarkerSize', 4);
    hold off
    ylabel(panels{p, 5})
    ax.YAxis(1).Color = [0 0 0];
    if logY
        set(gca, 'YScale', 'log');  ylim([base 3 * max(nAll)])
    else
        ylim([0 1.12 * max(nAll)])
    end

    yyaxis right
    hFrac = plot(ctrs, frac, '-o', 'Color', [0.80 0 0], 'MarkerFaceColor', [0.80 0 0], ...
        'MarkerSize', 4, 'LineWidth', 1.2);
    ylabel('Fraction with results')
    ax.YAxis(2).Color = [0 0 0];
    ylim([0 1.05 * max([frac(ok), 0.01])])

    xlim(edges([1 end]))
    xlabel(panels{p, 4})
    grid on;  box on
    set(gca, 'GridLineStyle', ':', 'GridAlpha', 0.6, 'Layer', 'top', 'FontSize', fontSize)
    text(0.03, 0.97, panels{p, 6}, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'FontWeight', 'bold', 'FontSize', fontSize + 3)

    if p == 1, hLeg = [b(2), b(1), hEvt, hFrac]; end
end

% one legend above all panels, so it covers no data
lg = legend(hLeg, {'Split', 'Null (in a, b: earthquakes with nulls only)', 'Candidates', ...
    'Fraction with results'}, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', fontSize);
lg.Position(1:2) = [0.5 - lg.Position(3)/2, 0.955];

exportgraphics(fig, fullfile(figDir, 'event_histograms.pdf'), 'ContentType', 'vector')
fprintf('Saved %s\n', fullfile(figDir, 'event_histograms.pdf'))


%% ---- local functions ----
function d = gcdist(lat1, lon1, lat2, lon2)
    % Great-circle distance in degrees
    lat1 = deg2rad(lat1);  lon1 = deg2rad(lon1);
    lat2 = deg2rad(lat2);  lon2 = deg2rad(lon2);
    d = acosd(max(-1, min(1, ...
        sin(lat1).*sin(lat2) + cos(lat1).*cos(lat2).*cos(lon2-lon1))));
end

function baz = backazimuth(lat1, lon1, lat2, lon2)
    % Azimuth from point 1 (station) to point 2 (event), degrees from north
    lat1 = deg2rad(lat1);  lon1 = deg2rad(lon1);
    lat2 = deg2rad(lat2);  lon2 = deg2rad(lon2);
    dlon = lon2 - lon1;
    x    = sin(dlon) .* cos(lat2);
    y    = cos(lat1).*sin(lat2) - sin(lat1).*cos(lat2).*cos(dlon);
    baz  = mod(rad2deg(atan2(x, y)) + 360, 360);
end
