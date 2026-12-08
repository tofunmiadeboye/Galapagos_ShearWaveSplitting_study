% split_catalogue_test3.m
%
% Test 3 applied to the SPLITS: do split back-azimuths avoid the fast and
% slow axes more than random events from the earthquake catalogue would?
%
% Single-layer anisotropy predicts that an event arriving with its BAZ
% parallel or perpendicular to the fast direction gives a null, so
% measurable splits should be scarce at low Delta, where
%
%     Delta = | mod(BAZ - phi + 45, 90) - 45 |      (0 to 45 degrees)
%
% Delta = 0  -> BAZ parallel or perpendicular to phi
% Delta = 45 -> BAZ maximally oblique to phi
%
% Every split in Table 1 is used, at every station with at least one
% split, and each split is compared with its OWN measured fast direction
% phi (no stacking, no station averages). Because a measured phi close to
% the BAZ (or 90 deg from it) is hard to obtain, part of any avoidance of
% low Delta comes from the measurement itself.
%
% The observed splits are compared with random sets of catalogue events:
% for each split, one event is drawn from its station's candidate list
% (without repeating an event at that station), with magnitude weights so
% the draws have the magnitude distribution of Table 1, and its Delta is
% computed against that split's phi.
%
% Uses base MATLAB only (no toolboxes). Requires R2016b or later.
%
% INPUT FILES (in the folder the script is run from):
%   catalogue_cmt.txt (Global CMT, written by make_cmt_catalogue.m), table1.txt, stations.txt
% OUTPUT: printed results and figures saved in ./figures
%
% Written by Claude Opus 5.5 12/2/2026
% Some comments added and some variable names modified by G.Ito

clear; clc;

%% ------------------------------------------------------------------------
%  User settings
% -------------------------------------------------------------------------
fCatalogue = 'catalogue_cmt.txt';   % Global CMT events, written by make_cmt_catalogue.m
fTable1    = 'table1.txt';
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
%  Select every station with at least one split
% -------------------------------------------------------------------------
staAll = unique(T1.sta);
keep = {};
for k = 1:numel(staAll)
    if any(strcmp(T1.sta, staAll{k}) & ~T1.isNull)
        keep{end+1,1} = staAll{k};
    end
end
nSta = numel(keep);  %number of stations with events from Table 1
fprintf('%d stations with splits\n', nSta);

% Station coordinates for the kept stations
sLat = nan(nSta,1); sLon = nan(nSta,1); sOn = nan(nSta,1); sOff = nan(nSta,1);
for k = 1:nSta
    j = find(strcmp(ST.sta, keep{k}));
    sLat(k) = ST.lat(j); sLon(k) = ST.lon(j); sOn(k) = ST.tOn(j); sOff(k) = ST.tOff(j);
    % sanity check: recompute Table 1 distances/BAZs from the station location
    i = strcmp(T1.sta, keep{k});
    [d, b] = distBaz(sLat(k), sLon(k), T1.evlat(i), T1.evlon(i));
    fprintf('  %s  max|dDist| %.2f  max|dBAZ| %.2f\n', keep{k}, ...
        max(abs(d - T1.dist(i))), max(abs(angDiff(b, T1.baz(i)))));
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
pool = struct('baz', {}, 'w', {}, 'nSplit', {}, 'ref', {}, 'mag', {});
obsSplit_Deltas = [];
for k = 1:nSta  %nSta is unique stations with events in Table 1
    [d, b] = distBaz(sLat(k), sLon(k), C.lat, C.lon);  %distance and BAZ for all Catalogue events
    use = d >= distMin & d <= distMax & C.t > sOn(k) & C.t < sOff(k) ...
          & b >= bazMin & b <= bazMax;
    pool(k).baz = b(use);                    %baz of all candidate event at station k
    pool(k).w   = magWeight(C.mag(use));     % bin weight for the input magnitudes at station k
    pool(k).mag = C.mag(use);                % magnitude of each candidate event (for figure)
    pool(k).w   = pool(k).w(:) / sum(pool(k).w);  % probability of drawing each event. By normalizing
                                                  % by all bin weights the sum of pool(k).w=1. 

    % Observed Delta for this station's splits
    iS = strcmp(T1.sta, keep{k}) & ~T1.isNull; %indices of results that are not nulls (only splits)
    pool(k).nSplit = sum(iS);              %number of splits at station k
    pool(k).phi = T1.phi(iS);              %array of nSplit fast directions for station k 
    obsSplit_Deltas = [obsSplit_Deltas; foldDelta(T1.baz(iS), pool(k).phi)];  %building the vector of observed deltas
    fprintf('  %s: %d candidate events, %d splits\n', keep{k}, ...
        numel(pool(k).baz), pool(k).nSplit);
end
nS = numel(obsSplit_Deltas);

%% ------------------------------------------------------------------------
%  STEP 3: random draws
%  For each station draw as many catalogue events as it has splits
%  (weighted, without replacement) and compute Delta, the j-th drawn
%  event against the j-th split's own phi. Pooling all stations gives one
%  random set of nS Deltas, the same size and station mix as the observed
%  splits, each measured against a real split's phi.
%  Repeat nDraw times.
% -------------------------------------------------------------------------
Delta_all_drawn_events = nan(nDraw, nS);
magDrawCnt = zeros(1, numel(magEdges)-1);  % magnitudes of all drawn events
for r = 1:nDraw
    delta_events_this_draw = [];
    for k = 1:nSta
        iS = weightedSampleNoRep(pool(k).w, pool(k).nSplit); 
        % Draw nSplit indices without replacement with probabilities proportional 
        % to w, the probability of drawing a given magnitude based on the distribution
        % of magnitudes of useable events.  The indices pertain to the list
        % of the candidate (catalogue) events (relative to that station). 
        % Note: pool(k) is pertains to all catalogue events relative to
        % station k
        magDrawCnt = magDrawCnt + histcounts(pool(k).mag(iS), magEdges);
        delta_events_this_draw = [delta_events_this_draw; foldDelta(pool(k).baz(iS), pool(k).phi)];
    end
    Delta_all_drawn_events(r,:) = delta_events_this_draw(:)';
end
%Delta_all_drawn_events is nDraw x nS (10000 x 68: 68 random values of delta for
%each of the 10,000 draws)  nS = 68 is the number of splits.  
Delta_drawn_Mean = mean(Delta_all_drawn_events, 2);  %10000 mean deltas across all stations


%% ------------------------------------------------------------------------
%  STEP 4: p-values (one-sided; +1 counts the observed set itself)
%  pMean=fraction of draws with mean Delta as LARGE or larger than observed
%  Low Delta  : fraction of draws with as FEW events below the threshold
%               as observed (the dearth of splits near the axes)
% -------------------------------------------------------------------------
pMean = (sum(Delta_drawn_Mean >= mean(obsSplit_Deltas)) + 1) / (nDraw + 1);
fprintf('\nSplits: n=%d  mean Delta %.1f  expected %.1f (90%%: %.1f-%.1f)  p = %.4f\n', ...
    nS, mean(obsSplit_Deltas), mean(Delta_drawn_Mean), prctile5(Delta_drawn_Mean, 5), prctile5(Delta_drawn_Mean, 95), pMean);

simLow = zeros(nDraw, numel(lowThr));  obsLow = zeros(1, numel(lowThr));
pLow = zeros(1, numel(lowThr));
for t = 1:numel(lowThr)
    obsLow(t)    = sum(obsSplit_Deltas < lowThr(t));
    simLow(:,t)  = sum(Delta_all_drawn_events < lowThr(t), 2);  %for each 10,000 draws this is the number of
                                                                %events with delta < the 3 values of lowThr
    pLow(t)      = (sum(simLow(:,t) <= obsLow(t)) + 1) / (nDraw + 1);  %probability of getting the number
                                                                       % of observed deltas or less
    fprintf('Delta < %2g: observed %2d (%.2f), expected %.1f (90%%: %g-%g)  p = %.5f\n', ...
        lowThr(t), obsLow(t), obsLow(t)/nS, mean(simLow(:,t)), ...
        prctile5(simLow(:,t), 5), prctile5(simLow(:,t), 95), pLow(t));
end

%% ------------------------------------------------------------------------
%  Figure: observed vs expected Delta distribution for the splits
%  Left : histogram of observed split Delta, with the expected histogram
%         (all simulated Deltas pooled, scaled to the number of splits)
%  Right: number of splits with Delta < threshold in each draw, against
%         the observed number
% -------------------------------------------------------------------------
tf      = min(3, numel(lowThr));                    % threshold to plot (20 deg)
edges   = 0:5:45;
ctr     = edges(1:end-1) + 2.5;
expCnt  = histcounts(Delta_all_drawn_events(:), edges) / nDraw;      % expected per bin
blue    = [0.04 0.37 0.53];

figure(1); clf;
set(gcf,'Color','w', 'Position', [100 100 1100 380]);
%--------------------------------------------------------------------------
% Histograms of simulated and observed deltas 
%--------------------------------------------------------------------------
subplot(1,2,1); hold on; box on;
bar(ctr, expCnt, 1, 'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'w');
histogram(obsSplit_Deltas, edges, 'DisplayStyle', 'stairs', 'EdgeColor', blue, 'LineWidth', 2.2);
xlim([0 45]); xticks(0:5:45);
xlabel('\Delta to nearest fast/slow axis (\circ)'); ylabel('Count');
legend({'Expected from catalogue draws', sprintf('Observed splits (n=%d)', nS)}, ...
    'Location', 'northwest', 'Box', 'off');
title(sprintf('Splits vs random catalogue events, %d stations', nSta));

%--------------------------------------------------------------------------
% Histograms of simulated and observed deltas
%--------------------------------------------------------------------------
subplot(1,2,2); hold on; box on;
histogram(simLow(:,tf), -0.5:1:(max(simLow(:,tf))+1.5), ...
    'FaceColor', [0.8 0.8 0.8], 'EdgeColor', 'w');
yl = ylim;
plot(obsLow(tf)*[1 1], yl*0.85, '-', 'Color', blue, 'LineWidth', 2.5);
xlabel(sprintf('Number of splits with \\Delta < %g\\circ', lowThr(tf)));
ylabel('Number of draws');
legend({'Random catalogue draws', sprintf('Observed splits (%d)', obsLow(tf))}, ...
    'Location', 'northwest', 'Box', 'off');
title(sprintf('p = %.4f', pLow(tf)));
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 16);   % larger text for the saved figure
for a = findall(gcf, 'Type', 'axes')', ylim(a, ylim(a) .* [1 1.3]); end   % headroom so legends clear the bars
if exist(fullfile(pwd, 'figures'), 'dir') ~= 7, mkdir('figures'); end   % create ./figures if missing
exportgraphics(gcf, fullfile('figures', 'test3_splits_vs_catalogue.png'), 'Resolution', 300);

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
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 16);   % larger text for the saved figure
for a = findall(gcf, 'Type', 'axes')', ylim(a, ylim(a) .* [1 1.3]); end   % headroom so legends clear the bars
exportgraphics(gcf, fullfile('figures', 'test3_magnitude_check.png'), 'Resolution', 300);  % shared by nulls and splits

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
