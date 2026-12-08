% null_permutation_test.m
%
% Test 2: Permutation test of nulls against splits.
%
% Do SKS/SKKS nulls arrive closer to the fast or slow axis than splits at
% the same stations? For every measurement (null or split) we compute
%
%     Delta = | mod(BAZ - phiRef + 45, 90) - 45 |      (0 to 45 degrees)
%
% Delta = 0  -> BAZ parallel or perpendicular to the station's fast axis
% Delta = 45 -> BAZ maximally oblique
%
% Test statistic: mean Delta(nulls) - mean Delta(splits). A negative value
% means nulls lie closer to the axes. Its significance is found by
% shuffling the null/split labels many times and counting how often the
% shuffled difference is as negative as the observed one.
%
% Only stations with BOTH splits and nulls are used.
%
% Uses base MATLAB only (no toolboxes). Requires R2016b or later (local
% functions in a script).
%
% INPUT FILES (same formats as null_catalogue_test.m)
%   table1.txt         : one measurement per line
%                        Sta date time evlat evlon evdep BAZ dist Mw phase
%                        c11 c12 [phi dphi dt ddt quality]
%                        Null rows: 13 fields, last = 'Null'
%                        Split rows: 17 fields, phi in field 13
%   table2_stacked.txt : Sta  phi ± dphi  dt ± ddt
%
% This code was written by Claude Opus 5.5 (Anthropic) on 11/27/2026.
% It was checked and verified by ....
% The authors are responsible for checking this script and verifying
% that its results are accurate.

clear; clc;

%% ------------------------------------------------------------------------
%  User settings
% -------------------------------------------------------------------------
fTable1 = 'table1.txt';
fTable2 = 'table2_stacked.txt';

% Reference fast direction phiRef for each station: stacked phi from
% Table 2 for stations with more than one split, the single split's phi
% for stations with one split (same as the catalogue test).

oneMeasurementPerEvent = true;   % true: keep one row per station, earthquake and
                                 % result type (null or split), removing repeated
                                 % rows (e.g. SKS and SKKS from the same event)

nPerm = 10000;
rng(1);

%% ------------------------------------------------------------------------
%  Read Table 1
% -------------------------------------------------------------------------
L = readLines(fTable1);
n = numel(L);
sta = cell(n,1);  baz = nan(n,1);  phi = nan(n,1);  isNull = false(n,1);
evlat = nan(n,1);  evlon = nan(n,1);  evdep = nan(n,1);
for i = 1:n
    t = strsplit(strtrim(L{i}));
    sta{i}    = t{1};
    evlat(i)  = str2double(t{4});
    evlon(i)  = str2double(t{5});
    evdep(i)  = str2double(t{6});
    baz(i)    = str2double(t{7});
    isNull(i) = strcmpi(t{end}, 'Null');
    if ~isNull(i), phi(i) = str2double(t{13}); end
end

% Optionally keep one row per station, earthquake (location + depth) and
% result type, so repeated rows are not counted as independent measurements
if oneMeasurementPerEvent
    key = strcat(string(sta), '_', string(evlat), '_', string(evlon), '_', string(evdep), '_', string(isNull));
    [~, iu1] = unique(key, 'stable');
    fprintf('Removed %d repeated station-event rows\n', n - numel(iu1));
    sta = sta(iu1);  baz = baz(iu1);  phi = phi(iu1);  isNull = isNull(iu1);
    evlat = evlat(iu1);  evlon = evlon(iu1);  evdep = evdep(iu1);
end

%% ------------------------------------------------------------------------
%  Read Table 2 (stacked phi)
% -------------------------------------------------------------------------
L = readLines(fTable2);
stkSta = {};  stkPhi = [];
for i = 1:numel(L)
    tok = regexp(L{i}, '^\s*(G\d+)\s+(-?\d+\.?\d*)', 'tokens', 'once');
    if ~isempty(tok)
        stkSta{end+1,1} = tok{1};  stkPhi(end+1,1) = str2double(tok{2});
    end
end

%% ------------------------------------------------------------------------
%  Select stations and compute Delta for every measurement
% -------------------------------------------------------------------------
staAll = unique(sta);
keep = {};
D = zeros(0,1);  lab = false(0,1);  grp = zeros(0,1);  % Delta, isNull label, station index
for k = 1:numel(staAll)
    s  = staAll{k};
    iS = find(strcmp(sta, s) & ~isNull);
    iN = find(strcmp(sta, s) &  isNull);
    if isempty(iS) || isempty(iN), continue; end          % need both

    % Reference phi: stacked if >1 split, otherwise the single split
    if numel(iS) == 1
        pRef = phi(iS);
    else
        j = find(strcmp(stkSta, s));
        if isempty(j)
            error('%s has %d splits but no stacked phi in %s', s, numel(iS), fTable2);
        end
        pRef = stkPhi(j);
    end

    keep{end+1,1} = s;  g = numel(keep);

    % Delta for nulls and splits, both against the same pRef
    D   = [D;   foldDelta(baz(iN), pRef);  foldDelta(baz(iS), pRef)];
    lab = [lab; true(numel(iN),1);         false(numel(iS),1)];
    grp = [grp; g*ones(numel(iN)+numel(iS),1)];
    fprintf('%s  phiRef %7.1f  nulls %d  splits %d\n', s, pRef, numel(iN), numel(iS));
end
nSta = numel(keep);

%% ------------------------------------------------------------------------
%  Observed statistic
% -------------------------------------------------------------------------
obsDiff = mean(D(lab)) - mean(D(~lab));
fprintf('\n%d stations, %d nulls, %d splits\n', nSta, sum(lab), sum(~lab));
fprintf('Mean Delta: nulls %.1f, splits %.1f, difference %.1f deg\n', ...
    mean(D(lab)), mean(D(~lab)), obsDiff);
fprintf('Fraction Delta < 15 deg: nulls %.2f, splits %.2f\n', ...
    mean(D(lab) < 15), mean(D(~lab) < 15));

%% ------------------------------------------------------------------------
%  Permutations
%  (a) pooled : shuffle null/split labels across all measurements
%  (b) within : shuffle labels only within each station, so every station
%               keeps its own numbers of nulls and splits and its own
%               reference phi
%  One-sided p = fraction of shuffles with difference <= observed
%  (+1 counts the observed labelling itself)
% -------------------------------------------------------------------------
permPooled = nan(nPerm,1);  permWithin = nan(nPerm,1);
for r = 1:nPerm
    Lp = lab(randperm(numel(lab)));
    permPooled(r) = mean(D(Lp)) - mean(D(~Lp));

    Lw = lab;
    for g = 1:nSta
        ii = find(grp == g);
        Lw(ii) = lab(ii(randperm(numel(ii))));
    end
    permWithin(r) = mean(D(Lw)) - mean(D(~Lw));
end
pPooled = (sum(permPooled <= obsDiff) + 1) / (nPerm + 1);
pWithin = (sum(permWithin <= obsDiff) + 1) / (nPerm + 1);
fprintf('Pooled shuffle        : p = %.4f\n', pPooled);
fprintf('Within-station shuffle: p = %.4f\n', pWithin);

%% ------------------------------------------------------------------------
%  Leave-one-station-out check (within-station shuffle)
%  Shows whether any single station drives the result
% -------------------------------------------------------------------------
nLoso = 3000;
fprintf('\nLeave one station out:\n');
for g = 1:nSta
    m  = grp ~= g;
    Dm = D(m);  Lm = lab(m);  Gm = grp(m);
    o  = mean(Dm(Lm)) - mean(Dm(~Lm));
    c  = 0;
    for r = 1:nLoso
        Lw = Lm;
        for h = unique(Gm)'
            ii = find(Gm == h);
            Lw(ii) = Lm(ii(randperm(numel(ii))));
        end
        c = c + ((mean(Dm(Lw)) - mean(Dm(~Lw))) <= o);
    end
    fprintf('  drop %s: difference %6.1f  p = %.3f\n', keep{g}, o, (c+1)/(nLoso+1));
end

%% ------------------------------------------------------------------------
%  Figures
% -------------------------------------------------------------------------
figure('Color','w', 'Position', [100 100 1100 430]);
subplot(1,2,1); hold on; box on;
edges = 0:5:45;
histogram(D(~lab), edges, 'FaceColor', [0.04 0.37 0.53], 'FaceAlpha', 0.45, 'EdgeColor', 'w');
histogram(D(lab),  edges, 'DisplayStyle', 'stairs', 'EdgeColor', [0.75 0.22 0.17], 'LineWidth', 2);
xlim([0 45]); xlabel('\Delta to nearest fast/slow axis (\circ)'); ylabel('Count');
legend({sprintf('Splits (n=%d)', sum(~lab)), sprintf('Nulls (n=%d)', sum(lab))}, ...
       'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
set(gca, 'FontSize', 13);
text(-0.13, 1.02, 'a', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');

subplot(1,2,2); hold on; box on;
histogram(permWithin, 50, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'w');
yl = ylim;
plot(obsDiff*[1 1], yl, '-', 'Color', [0.75 0.22 0.17], 'LineWidth', 2.5);
xlabel('Mean \Delta(nulls) - mean \Delta(splits) (\circ)'); ylabel('Number of shuffles');
set(gca, 'FontSize', 13);
text(-0.13, 1.02, 'b', 'Units', 'normalized', 'FontSize', 18, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
if ~exist('figures', 'dir'), mkdir('figures'); end
exportgraphics(gcf, fullfile('figures', 'null_test2_nulls_vs_splits.png'), 'Resolution', 300);

%% ========================================================================
%  Local functions
% =========================================================================
function L = readLines(fname)
% Non-empty lines of a text file
txt = fileread(fname);
L = regexp(txt, '\r?\n', 'split');
L = L(~cellfun(@(x) isempty(strtrim(x)), L));
end

function D = foldDelta(baz, phi)
% Angle (0-45 deg) from BAZ to the nearest fast or slow axis
D = abs(mod(baz - phi + 45, 90) - 45);
end
