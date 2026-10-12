%% ================================================================
%  plot_event_histograms.m
%
%  Four-panel histogram of the source parameters of the teleseismic
%  events: (a) depth, (b) magnitude, (c) back-azimuth, (d) epicentral
%  distance. In each panel:
%    Blue bars   = events with a split (Good + Fair)
%    Gray bars   = events with a null
%    Yellow line = all candidate events
%    Red line    = fraction of candidate events that gave a result
%
%  Inputs:  input/harvardCMT.mat, input/splitting_results.xlsx
%  Output:  figures/event_histograms.pdf
%% ================================================================
clc; clear;

%% Input and output locations (relative to this script)
here    = fileparts(mfilename('fullpath'));
cmtFile = fullfile(here, 'input', 'harvardCMT.mat');
xlsFile = fullfile(here, 'input', 'splitting_results.xlsx');
figDir  = fullfile(here, 'figures');
if ~exist(figDir, 'dir'); mkdir(figDir); end

%% Event selection criteria
startDate = datenum(2023, 3, 23);   % deployment period
endDate   = datenum(2024, 7,  4);
minMw     = 6.0;    maxMw    = 10.0;
minDist   = 85;     maxDist  = 150;    % epicentral distance (deg)
minDepth  = 0;      maxDepth = 1000;   % km

%% Histogram bin edges
depthBins = 0   : 50  : 700;
magBins   = 5.5 : 0.5 : 8.5;
baziBins  = 0   : 20  : 360;
distBins  = 80  : 5   : 155;

%% 1) Load splitting results
% Header and data rows are given explicitly so that any notes typed to
% the right of the table do not disturb the header detection
T = readtable(xlsFile, 'VariableNamingRule', 'preserve', ...
    'ReadVariableNames', true, 'VariableNamesRange', 'A1', 'DataRange', 'A2');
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

% Station coordinates and array centroid
[~, ia] = unique(T.Station);
stnLat  = T.('Station Lat')(ia);
stnLon  = T.('Station Lon')(ia);
refLat  = mean(stnLat);
refLon  = mean(stnLon);

%% 2) Load CMT catalog and select candidate events
load(cmtFile, 'cmt')
cmtDate = datenum(double(cmt.year), double(cmt.month), double(cmt.day));
inDate  = cmtDate >= startDate & cmtDate <= endDate;
inMw    = cmt.Mw >= minMw & cmt.Mw <= maxMw;
inDepth = cmt.depth >= minDepth & cmt.depth <= maxDepth;
idx     = find(inDate & inMw & inDepth);

% Keep events within the distance range of at least one station
inDist = false(size(idx));
for s = 1:length(stnLat)
    d      = gcdist(stnLat(s), stnLon(s), cmt.lat(idx), cmt.long(idx));
    inDist = inDist | (d >= minDist & d <= maxDist);
end
candIdx = idx(inDist);
fprintf('Candidate earthquakes: %d\n', numel(candIdx))

% Candidate parameters, measured from the array centroid
candDepth = cmt.depth(candIdx);
candMw    = cmt.Mw(candIdx);
candDist  = gcdist(refLat, refLon, cmt.lat(candIdx), cmt.long(candIdx));
candBazi  = backazimuth(refLat, refLon, cmt.lat(candIdx), cmt.long(candIdx));

%% 3) Reconcile candidates with accepted measurements
% Measured events are binned with the distance and back-azimuth of the
% station that recorded them, while candidates are binned from the array
% centroid. The same event can therefore fall in different bins in the two
% counts, and an event with a split at one station and a null at another
% can fall in two bins. To keep the counts consistent, every candidate on
% a date with an accepted measurement is replaced by one entry per
% accepted measurement, carrying that measurement's own depth, magnitude,
% distance and back-azimuth. Candidates on other dates are unchanged.
accRows = [splIdx(:); nulIdx(:)];
if isdatetime(T.Date)
    dateVec = T.Date;
else
    dateVec = datetime(string(T.Date), 'InputFormat', 'dd-MMM-yyyy HH:mm:ss');
end
measYear = year(dateVec(accRows));
measJJJ  = T.JulianDay(accRows);

candYear = cmt.year(candIdx);
candJJJ  = cmt.jjj(candIdx);
isMeasuredDate = false(size(candIdx));
for k = 1:numel(candIdx)
    isMeasuredDate(k) = any(measYear == candYear(k) & measJJJ == candJJJ(k));
end

keep      = ~isMeasuredDate;
candDepth = [candDepth(keep(:)); T.Depth(accRows)];
candMw    = [candMw(keep(:));    T.Mw(accRows)];
candDist  = [candDist(keep(:));  T.Distance(accRows)];
candBazi  = [candBazi(keep(:));  T.Backazimuth(accRows)];

fprintf('Replaced %d candidates on measured dates with %d measured entries (%d -> %d)\n', ...
    sum(isMeasuredDate), numel(accRows), numel(candIdx), numel(candDepth))

%% 4) Count per bin
% each row: split values, null values, candidate values, bin edges, label
panels = {
    T.Depth(splIdx),       T.Depth(nulIdx),       candDepth, depthBins, 'Depth (km)',              '(a)'
    T.Mw(splIdx),          T.Mw(nulIdx),          candMw,    magBins,   'Magnitude (M_w)',         '(b)'
    T.Backazimuth(splIdx), T.Backazimuth(nulIdx), candBazi,  baziBins,  'Back-azimuth (°)',        '(c)'
    T.Distance(splIdx),    T.Distance(nulIdx),    candDist,  distBins,  'Epicentral Distance (°)', '(d)'
};

%% 5) Plot
fig = figure('Position', [100 80 950 700]);

% Shared y-axis limits across all panels
maxMeas = 85;
maxFrac = 1.05;

for p = 1:4
    edges = panels{p,4};
    nSpl  = histcounts(panels{p,1}, edges);
    nNul  = histcounts(panels{p,2}, edges);
    nAll  = histcounts(panels{p,3}, edges);
    frac  = fractionWithResults(nSpl + nNul, nAll);
    ctrs  = edges(1:end-1) + diff(edges)/2;

    ax = subplot(2,2,p);

    % Left axis: stacked bars and the candidate-event line (counts)
    yyaxis left
    b = bar(ctrs, [nNul(:), nSpl(:)], 'stacked', 'BarWidth', 1);
    b(1).FaceColor = [0.40 0.40 0.40];   % gray, nulls
    b(2).FaceColor = [0.20 0.45 0.80];   % blue, splits
    set(b, 'EdgeColor', 'none')
    hold on
    hEvt = plot(ctrs, nAll, '-o', ...
        'Color',           [0.93 0.69 0.13], ...
        'LineWidth',       1.8, ...
        'MarkerFaceColor', [0.93 0.69 0.13], ...
        'MarkerSize',      4);
    hold off
    ylabel('Measurements')
    ax.YAxis(1).Color = [0 0 0];
    ylim([0 maxMeas])

    % Right axis: fraction of candidates with a result
    yyaxis right
    hFrac = plot(ctrs, frac, '-o', ...
        'Color',           [0.80 0.00 0.00], ...
        'MarkerFaceColor', [0.80 0.00 0.00], ...
        'MarkerSize',      4, ...
        'LineWidth',       1.2);
    ylabel('Fraction w/ results')
    ax.YAxis(2).Color = [0 0 0];
    ylim([0 maxFrac])

    xlabel(panels{p,5})
    grid on
    set(gca, 'GridLineStyle',':', 'GridAlpha',0.6, 'Layer','top')
    box on
    text(0.03, 0.97, panels{p,6}, 'Units','normalized', ...
         'VerticalAlignment','top', 'FontWeight','bold', 'FontSize',11)

    if p == 1
        legend([b(2), b(1), hEvt, hFrac], ...
            {'Splits','Nulls','Events','Fraction w/ results'}, 'Location','north')
    end
end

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

function frac = fractionWithResults(nResult, nCandidates)
    % Fraction per bin; NaN where a bin has no candidate events
    nResult = min(nResult, nCandidates);
    frac = nan(size(nCandidates));
    ok = nCandidates > 0;
    frac(ok) = nResult(ok) ./ nCandidates(ok);
end
