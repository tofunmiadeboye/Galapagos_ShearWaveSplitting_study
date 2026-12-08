% null_catalogue_test3.m
%
% Test 3 applied to the NULLS: are null back-azimuths closer to the fast
% and slow axes than random events from the earthquake catalogue would be?
%
% Single-layer anisotropy predicts that an event arriving with its BAZ
% parallel or perpendicular to the fast direction gives a null, so
% nulls should be concentrated at low Delta, where
%
%     Delta = | mod(BAZ - phi + 45, 90) - 45 |      (0 to 45 degrees)
%
% Delta = 0  -> BAZ parallel or perpendicular to phi
% Delta = 45 -> BAZ maximally oblique to phi
%
% Every null in Table 1 is used, at every station with at least one null
% and at least one split. A null has no measured fast direction, so each
% null is compared with its station's reference fast direction phi, chosen
% as in null_catalogue_test.m: the stacked phi from Table 2 if the station
% has more than one split, or the phi of its single split otherwise. Nulls
% at stations without any split have no reference phi and are not used.
%
% The observed nulls are compared with random sets of catalogue events:
% for each null, one event is drawn from its station's candidate list
% (without repeating an event at that station), with magnitude weights so
% the draws have the magnitude distribution of Table 1, and its Delta is
% computed against that station's reference phi.
%
% Uses base MATLAB only (no toolboxes). Requires R2016b or later.
%
% INPUT FILES (in the folder the script is run from): same as
% split_catalogue_test3.m, plus the stacked fast directions (Table 2)
%   catalogue_cmt.txt (Global CMT, written by make_cmt_catalogue.m), table1.txt, stations.txt, table2_stacked.txt
% OUTPUT: printed results and figures saved in ./figures
%
% Written by Claude Opus 5.5 12/3/2026, following the template of
% split_catalogue_test2.m (comments and variable names by G.Ito)

clear; clc;

%% ------------------------------------------------------------------------
%  User settings
% -------------------------------------------------------------------------
fCatalogue = 'catalogue_cmt.txt';   % Global CMT events, written by make_cmt_catalogue.m
fTable1    = 'table1.txt';
fTable2    = 'table2_stacked.txt';
fStations  = 'stations.txt';

magEdges = [6.0 6.2 6.4 6.6 6.8 7.0 9.9];  % magnitude bins for weights
nDraw    = 10000;                % number of random draws
lowThr   = [10 15 20];           % "low Delta" thresholds (deg); the
                                 % figure uses the third one (20 deg,
                                 % the median error of the splits)
rng(1);                          % fixed seed for reproducibility

%% ------------------------------------------------------------------------
%  Read Table 1 (splits and nulls)
% -------------------------------------------------------------------------
L = readLines(fTable1);
n = numel(L);
T1.sta   = cell(n,1);
T1.evlat = nan(n,1);  T1.evlon = nan(n,1);  T1.evdep = nan(n,1);
T1.baz   = nan(n,1);  T1.dist  = nan(n,1);  T1.mag   = nan(n,1);
T1.phi   = nan(n,1);  T1.isNull = false(n,1);
for i = 1:n
    t = strsplit(strtrim(L{i}));
    T1.sta{i}   = t{1};
    T1.evlat(i) = str2double(t{4});
    T1.evlon(i) = str2double(t{5});
    T1.evdep(i) = str2double(t{6});
    T1.baz(i)   = str2double(t{7});
    T1.dist(i)  = str2double(t{8});
    T1.mag(i)   = str2double(t{9});
    T1.isNull(i) = strcmpi(t{end}, 'Null');
    if ~T1.isNull(i)
        T1.phi(i) = str2double(t{13});   % individual split fast direction
    end
end
distMin=min(T1.dist); distMax=max(T1.dist);
bazMin=min(T1.baz); bazMax=max(T1.baz);

%% ------------------------------------------------------------------------
%  Read Table 2 (stacked fast directions, as in null_catalogue_test.m)
% -------------------------------------------------------------------------
L = readLines(fTable2);
T2.sta = {};  T2.phi = [];
for i = 1:numel(L)
    tok = regexp(L{i}, '^\s*(G\d+)\s+(-?\d+\.?\d*)', 'tokens', 'once');
    if ~isempty(tok)
        T2.sta{end+1,1} = tok{1};
        T2.phi(end+1,1) = str2double(tok{2});
    end
end

%% ------------------------------------------------------------------------
%  Read station locations and recording periods
% -------------------------------------------------------------------------
L = readLines(fStations);
ST.sta = {};  ST.lat = [];  ST.lon = [];  ST.tOn = [];  ST.tOff = [];
for i = 1:numel(L)
    t = strsplit(strtrim(L{i}));
    if numel(t) < 9 || isnan(str2double(t{1})), continue; end  % skip stray lines
    ST.sta{end+1,1} = sprintf('G%02d', str2double(t{1}));
    ST.lat(end+1,1) = str2double(t{4});
    ST.lon(end+1,1) = str2double(t{5});
    ST.tOn(end+1,1) = datenum(t{7}, 'mm/dd/yy');
    if strcmpi(t{9}, 'NOT')
        ST.tOff(end+1,1) = NaN;               % not recovered: no data
    else
        ST.tOff(end+1,1) = datenum(t{9}, 'mm/dd/yy');
    end
end

%% ------------------------------------------------------------------------
%  Read catalogue
% -------------------------------------------------------------------------
L = readLines(fCatalogue);
nc = numel(L);
C.t = nan(nc,1); C.mag = nan(nc,1); C.lat = nan(nc,1); C.lon = nan(nc,1);
for i = 1:nc
    t = strsplit(strtrim(L{i}));
    C.t(i)   = datenum(t{2}, 'yyyy-mm-dd');
    C.mag(i) = str2double(t{4});
    C.lat(i) = str2double(t{5});
    C.lon(i) = str2double(t{6});
end

%% ------------------------------------------------------------------------
%  Select every station with at least one null and at least one split;
%  assign the reference phi (stacked phi from Table 2 if the station has
%  more than one split, else the single split's phi)
% -------------------------------------------------------------------------
staAll = unique(T1.sta);
keep = {};  phiRef = [];
for k = 1:numel(staAll)
    iS = strcmp(T1.sta, staAll{k}) & ~T1.isNull;
    iN = strcmp(T1.sta, staAll{k}) &  T1.isNull;
    if ~any(iS) || ~any(iN), continue; end
    if sum(iS) == 1
        p = T1.phi(iS);
    else
        j = find(strcmp(T2.sta, staAll{k}));
        if isempty(j)
            error('%s has %d splits but no stacked phi in %s', staAll{k}, sum(iS), fTable2);
        end
        p = T2.phi(j);
    end
    keep{end+1,1} = staAll{k};  phiRef(end+1,1) = p;
end
nSta = numel(keep);  %number of stations with nulls and splits from Table 1
fprintf('%d stations with nulls and splits (%d of %d nulls used)\n', nSta, ...
    sum(T1.isNull & ismember(T1.sta, keep)), sum(T1.isNull));

% Station coordinates for the kept stations
sLat = nan(nSta,1); sLon = nan(nSta,1); sOn = nan(nSta,1); sOff = nan(nSta,1);
for k = 1:nSta
    j = find(strcmp(ST.sta, keep{k}));
    sLat(k) = ST.lat(j); sLon(k) = ST.lon(j); sOn(k) = ST.tOn(j); sOff(k) = ST.tOff(j);
    % sanity check: recompute Table 1 distances/BAZs from the station location
    i = strcmp(T1.sta, keep{k});
    [d, b] = distBaz(sLat(k), sLon(k), T1.evlat(i), T1.evlon(i));
    fprintf('  %s  phi_ref %6.1f  max|dDist| %.2f  max|dBAZ| %.2f\n', keep{k}, ...
        phiRef(k), max(abs(d - T1.dist(i))), max(abs(angDiff(b, T1.baz(i)))));
end

%% ------------------------------------------------------------------------
%  STEP 2 (computed first because step 1 uses it): magnitude weights
%  Weight for a magnitude bin = (number of unique Table 1 events in the bin)
%  / (number of catalogue events in the bin within the distance window,
%  measured from the array centre). This is the fraction of catalogue
%  events of that size that produced a usable result (split OR null), so
%  it does not depend on the splitting outcome.
% -------------------------------------------------------------------------
% Unique Table 1 events (identified by location + depth; dates in Table 1
% contain typos, so they are not used)
[~, iu] = unique([T1.evlat T1.evlon T1.evdep], 'rows');
magT1 = T1.mag(iu);

[dC, ~] = distBaz(mean(sLat), mean(sLon), C.lat, C.lon);
inWin = dC >= distMin & dC <= distMax;

nCat = histcounts(C.mag(inWin), magEdges);
nT1  = histcounts(magT1, magEdges);
wBin = nT1 ./ nCat;             % number of events in Table 1 (per bin) divided
                                % by number of events in the catalogue. i.e., "bin weight"
fprintf('\nMagnitude weights:\n');
for b = 1:numel(wBin)
    fprintf('  Mw %.1f-%.1f : %2d / %2d = %.2f\n', magEdges(b), magEdges(b+1), ...
        nT1(b), nCat(b), wBin(b));
end
% "anonymous" function that returns the bin weight for an input magnitude
magWeight = @(m) wBin(min(max(discretize(m, magEdges), 1), numel(wBin)));

%% ------------------------------------------------------------------------
%  STEP 1: candidate events for each station
%  Catalogue events at 88-142 deg that occurred while the station was
%  recording (between deployment and recovery dates), restricted to the
%  back-azimuth window. Back-azimuths are computed from the station.
% -------------------------------------------------------------------------
pool = struct('baz', {}, 'w', {}, 'nNull', {}, 'ref', {}, 'mag', {});
obsNull_Deltas = [];
for k = 1:nSta  %nSta is unique stations with nulls and splits in Table 1
    [d, b] = distBaz(sLat(k), sLon(k), C.lat, C.lon);  %distance and BAZ for all Catalogue events
    use = d >= distMin & d <= distMax & C.t > sOn(k) & C.t < sOff(k) ...
          & b >= bazMin & b <= bazMax;
    pool(k).baz = b(use);                    %baz of all candidate event at station k
    pool(k).w   = magWeight(C.mag(use));     % bin weight for the input magnitudes at station k
    pool(k).mag = C.mag(use);                % magnitude of each candidate event (for figure)
    pool(k).w   = pool(k).w(:) / sum(pool(k).w);  % probability of drawing each event. By normalizing
                                                  % by all bin weights the sum of pool(k).w=1.

    % Observed Delta for this station's nulls
    iN = strcmp(T1.sta, keep{k}) & T1.isNull; %indices of results that are nulls
    pool(k).nNull = sum(iN);               %number of nulls at station k
    pool(k).phi = phiRef(k);               %reference fast direction for station k
    obsNull_Deltas = [obsNull_Deltas; foldDelta(T1.baz(iN), pool(k).phi)];  %building the vector of observed deltas
    fprintf('  %s: %d candidate events, %d nulls\n', keep{k}, ...
        numel(pool(k).baz), pool(k).nNull);
end
nN = numel(obsNull_Deltas);

%% ------------------------------------------------------------------------
%  STEP 3: random draws
%  For each station draw as many catalogue events as it has nulls
%  (weighted, without replacement) and compute Delta for each drawn event
%  against the station's reference phi. Pooling all stations gives one
%  random set of nN Deltas, the same size and station mix as the observed
%  nulls, each measured against the same phi as the observed nulls.
%  Repeat nDraw times.
% -------------------------------------------------------------------------
Delta_all_drawn_events = nan(nDraw, nN);
magDrawCnt = zeros(1, numel(magEdges)-1);  % magnitudes of all drawn events
for r = 1:nDraw
    delta_events_this_draw = [];
    for k = 1:nSta
        iN = weightedSampleNoRep(pool(k).w, pool(k).nNull);
        % Draw nNull indices without replacement with probabilities proportional
        % to w, the probability of drawing a given magnitude based on the distribution
        % of magnitudes of useable events.  The indices pertain to the list
        % of the candidate (catalogue) events (relative to that station).
        % Note: pool(k) is pertains to all catalogue events relative to
        % station k
        magDrawCnt = magDrawCnt + histcounts(pool(k).mag(iN), magEdges);
        delta_events_this_draw = [delta_events_this_draw; foldDelta(pool(k).baz(iN), pool(k).phi)];
    end
    Delta_all_drawn_events(r,:) = delta_events_this_draw(:)';
end
%Delta_all_drawn_events is nDraw x nN (nN random values of delta for
%each of the nDraw draws)  nN is the number of nulls used.
Delta_drawn_Mean = mean(Delta_all_drawn_events, 2);  %10000 mean deltas across all stations


%% ------------------------------------------------------------------------
%  STEP 4: p-values (one-sided; +1 counts the observed set itself)
%  pMean=fraction of draws with mean Delta as SMALL or smaller than observed
%  Low Delta  : fraction of draws with as MANY events below the threshold
%               as observed (the excess of nulls near the axes)
% -------------------------------------------------------------------------
pMean = (sum(Delta_drawn_Mean <= mean(obsNull_Deltas)) + 1) / (nDraw + 1);
fprintf('\nNulls: n=%d  mean Delta %.1f  expected %.1f (90%%: %.1f-%.1f)  p = %.4f\n', ...
    nN, mean(obsNull_Deltas), mean(Delta_drawn_Mean), prctile5(Delta_drawn_Mean, 5), prctile5(Delta_drawn_Mean, 95), pMean);

simLow = zeros(nDraw, numel(lowThr));  obsLow = zeros(1, numel(lowThr));
pLow = zeros(1, numel(lowThr));
for t = 1:numel(lowThr)
    obsLow(t)    = sum(obsNull_Deltas < lowThr(t));
    simLow(:,t)  = sum(Delta_all_drawn_events < lowThr(t), 2);  %for each 10,000 draws this is the number of
                                                                %events with delta < the 3 values of lowThr
    pLow(t)      = (sum(simLow(:,t) >= obsLow(t)) + 1) / (nDraw + 1);  %probability of getting the number
                                                                       % of observed deltas or more
    fprintf('Delta < %2g: observed %2d (%.2f), expected %.1f (90%%: %g-%g)  p = %.5f\n', ...
        lowThr(t), obsLow(t), obsLow(t)/nN, mean(simLow(:,t)), ...
        prctile5(simLow(:,t), 5), prctile5(simLow(:,t), 95), pLow(t));
end

%% ------------------------------------------------------------------------
%  Figure: observed vs expected Delta distribution for the nulls
%  Left : histogram of observed null Delta, with the expected histogram
%         (all simulated Deltas pooled, scaled to the number of nulls)
%  Right: number of nulls with Delta < threshold in each draw, against
%         the observed number
% -------------------------------------------------------------------------
tf      = min(3, numel(lowThr));                    % threshold to plot (20 deg)
edges   = 0:5:45;
ctr     = edges(1:end-1) + 2.5;
expCnt  = histcounts(Delta_all_drawn_events(:), edges) / nDraw;      % expected per bin
red     = [0.75 0.22 0.17];                         % null colour of null_catalogue_test.m

figure(1); clf;
set(gcf,'Color','w', 'Position', [100 100 1100 380]);
%--------------------------------------------------------------------------
% Histograms of simulated and observed deltas
%--------------------------------------------------------------------------
subplot(1,2,1); hold on; box on;
bar(ctr, expCnt, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'w');
histogram(obsNull_Deltas, edges, 'DisplayStyle', 'stairs', 'EdgeColor', red, 'LineWidth', 2.2);
xlim([0 45]); xticks(0:5:45);
xlabel('\Delta to nearest fast/slow axis (\circ)'); ylabel('Count');
legend({'Expected from catalogue draws', sprintf('Observed nulls (n=%d)', nN)}, ...
    'Location', 'northeast', 'Box', 'off');
title(sprintf('Nulls vs random catalogue events, %d stations', nSta));

%--------------------------------------------------------------------------
% Histograms of simulated and observed deltas
%--------------------------------------------------------------------------
subplot(1,2,2); hold on; box on;
histogram(simLow(:,tf), -0.5:1:(max(simLow(:,tf))+1.5), ...
    'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'w');
yl = ylim;
plot(obsLow(tf)*[1 1], yl*0.85, '-', 'Color', red, 'LineWidth', 2.5);
xlabel(sprintf('Number of nulls with \\Delta < %g\\circ', lowThr(tf)));
ylabel('Number of draws');
legend({'Random catalogue draws', sprintf('Observed nulls (%d)', obsLow(tf))}, ...
    'Location', 'northwest', 'Box', 'off');
title(sprintf('p = %.4f', pLow(tf)));
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 16);   % larger text for the saved figure
for a = findall(gcf, 'Type', 'axes')', ylim(a, ylim(a) .* [1 1.3]); end   % headroom so legends clear the bars
if exist(fullfile(pwd, 'figures'), 'dir') ~= 7, mkdir('figures'); end   % create ./figures if missing
exportgraphics(gcf, fullfile('figures', 'test3_nulls_vs_catalogue.png'), 'Resolution', 300);

%% ------------------------------------------------------------------------
%  Figure: frequency distribution of magnitude
%  Left : number of events per magnitude bin in the catalogue (88-142 deg
%         from the array centre, the set the weights are computed from)
%         and in Table 1 (unique events with a split or null)
%  Middle: the weight of each bin = Table 1 / catalogue (STEP 2)
%  Right : check of the weighting. Fraction of events per bin in Table 1
%          against the fraction among all events drawn in STEP 3. The
%          draws come from each station's own candidate list, so the two
%          should be similar but need not match exactly.
% -------------------------------------------------------------------------
nBin    = numel(magEdges) - 1;
binLab  = arrayfun(@(a,b) sprintf('%.1f-%.1f', a, b), magEdges(1:end-1), magEdges(2:end), ...
                   'UniformOutput', false);
binLab{end} = sprintf('%c%.1f', 8805, magEdges(end-1));   % last bin: >= 7.0
grey    = [0.75 0.75 0.75];  dark = [0.04 0.37 0.53];

figure(2); clf;
set(gcf,'Color','w', 'Position', [100 100 1250 360]);

subplot(1,3,1); hold on; box on;
bh = bar(1:nBin, [nCat(:) nT1(:)], 'grouped');
bh(1).FaceColor = grey;  bh(2).FaceColor = dark;
set(gca, 'XTick', 1:nBin, 'XTickLabel', binLab); xtickangle(30);
xlabel('Magnitude (Mw)'); ylabel('Number of events');
legend({sprintf('Catalogue, %g-%g\\circ (n=%d)', distMin, distMax, sum(nCat)), ...
        sprintf('Earthquakes with results (n=%d)', sum(nT1))}, 'Location', 'northeast', 'Box', 'off');
title('Magnitude distribution');

subplot(1,3,2); hold on; box on;
bar(1:nBin, wBin, 0.6, 'FaceColor', dark);
for b = 1:nBin
    text(b, wBin(b) + 0.02, sprintf('%d/%d', nT1(b), nCat(b)), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
end
set(gca, 'XTick', 1:nBin, 'XTickLabel', binLab); xtickangle(30);
ylim([0 max(wBin)*1.2]);
xlabel('Magnitude (Mw)'); ylabel('Weight (with results / catalogue)');
title('Sampling weight per magnitude bin');

subplot(1,3,3); hold on; box on;
fT1   = nT1 / sum(nT1);
fDraw = magDrawCnt / sum(magDrawCnt);
bh = bar(1:nBin, [fT1(:) fDraw(:)], 'grouped');
bh(1).FaceColor = dark;  bh(2).FaceColor = grey;
set(gca, 'XTick', 1:nBin, 'XTickLabel', binLab); xtickangle(30);
xlabel('Magnitude (Mw)'); ylabel('Fraction of events');
legend({'Earthquakes with results', 'Weighted random draws'}, 'Location', 'northeast', 'Box', 'off');
title('Check of the weighting');
% Panels a-b should be identical to figures/test3_magnitude_check.png from split_catalogue_test3.m;
% panel c differs slightly because the nulls are drawn instead of the splits
exportgraphics(gcf, fullfile('figures', 'test3_magnitude_check_nulls.png'), 'Resolution', 300);

fprintf('\nMagnitude fractions (Table 1 / draws):\n');
for b = 1:nBin
    fprintf('  %-8s %.2f / %.2f\n', binLab{b}, fT1(b), fDraw(b));
end

%% ========================================================================
%  Local functions
% =========================================================================
function L = readLines(fname)
% Read non-empty lines of a text file into a cell array
txt = fileread(fname);
L = regexp(txt, '\r?\n', 'split');
L = L(~cellfun(@(x) isempty(strtrim(x)), L));
end

%--------------------------------------------------------------------------
function [d, baz] = distBaz(sLat, sLon, eLat, eLon)
% Great-circle distance (deg) and back-azimuth (deg, from station to event,
% clockwise from north) on a sphere
la1 = deg2rad(sLat); lo1 = deg2rad(sLon);
la2 = deg2rad(eLat); lo2 = deg2rad(eLon);
c = sin(la1).*sin(la2) + cos(la1).*cos(la2).*cos(lo2 - lo1);
d = rad2deg(acos(min(max(c, -1), 1)));
baz = mod(rad2deg(atan2(sin(lo2 - lo1).*cos(la2), ...
      cos(la1).*sin(la2) - sin(la1).*cos(la2).*cos(lo2 - lo1))), 360);
end

%--------------------------------------------------------------------------
function D = foldDelta(baz, phi)
% Angle (0-45 deg) between BAZ and the nearest of phi, phi+90, phi+180,
% phi+270, i.e. to the nearest fast or slow axis.
% Mod sets the value of the argument between 0-90, i.e., for the fast and
% slow directions. Adding 45 shifts the function so mod(baz - phi + 45, 90)
% is 45 when baz-phi=0, 90, 180, 270, 360. Subracting 45 sets the function
% between -45 and 45.
D = abs(mod(baz - phi + 45, 90) - 45);
end

%--------------------------------------------------------------------------
function x = angDiff(a, b)
% Signed angular difference a-b in (-180, 180]
x = mod(a - b + 180, 360) - 180;
end

%--------------------------------------------------------------------------
function idx = weightedSampleNoRep(w, k)
% Draw k indices without replacement with probabilities proportional to w
% (sequential draws, removing each chosen event)
w = w(:);  idx = zeros(k,1);
for j = 1:k
    cw = cumsum(w) / sum(w);
    idx(j) = find(rand <= cw, 1, 'first');
    w(idx(j)) = 0;
end
end

%--------------------------------------------------------------------------
function q = prctile5(x, p)
% Percentile without the Statistics Toolbox
x = sort(x(:));  n = numel(x);
q = interp1((0.5:n)'/n * 100, x, min(max(p, 50/n), 100 - 50/n));
end
