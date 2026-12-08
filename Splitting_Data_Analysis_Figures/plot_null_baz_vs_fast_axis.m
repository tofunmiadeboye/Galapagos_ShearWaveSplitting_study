%% ================================================================
%  plot_null_baz_vs_fast_axis.m
%
%  Back-azimuthal distribution of the null measurements relative to
%  each station's mean fast axis. For every null, dBAZ is the angle
%  between the event back-azimuth and the circular mean of the Good and
%  Fair fast axes (phi_EV) at the same station, folded to 0-90 deg.
%  Only stations with both null and split measurements contribute.
%
%  A null is expected at dBAZ = 0 (incoming wave polarized parallel to
%  the fast axis) and at dBAZ = 90 (perpendicular). The dotted line marks
%  the median fast-axis uncertainty of the individual splits.
%
%  Test against chance (panel b and the printed summary): if the null
%  back-azimuths and the station-mean fast directions were unrelated,
%  each drawn at random from within its observed range, the probability
%  that one pair lies within 20 deg is
%      p0 = (1/(W_baz W_phi)) * double integral of [dBAZ < 20] dbaz dphi
%  where W_baz and W_phi are the widths of the two ranges. The chance of
%  k or more of the n nulls lying within 20 deg is the one-sided binomial
%      P(X >= k) = sum_{i=k..n} C(n,i) p0^i (1-p0)^(n-i)
%
%  Input:   input/splitting_results.xlsx
%  Outputs: figures/null_baz_vs_fast_axis.pdf
%           figures/null_baz_vs_fast_axis.xlsx   dBAZ of every null plotted
%           figures/null_baz_alignment_test.txt  ranges and binomial test
%% ================================================================
clc; clear;

%% Input and output locations (relative to this script)
here    = fileparts(mfilename('fullpath'));
xlsFile = fullfile(here, 'input', 'splitting_results.xlsx');
figDir  = fullfile(here, 'figures');
if ~exist(figDir, 'dir'); mkdir(figDir); end

binWidth = 20;   % deg

%% 1) Load splitting results
% Header and data rows are given explicitly so that any notes typed to
% the right of the table do not disturb the header detection
T = readtable(xlsFile, 'VariableNamingRule', 'preserve', ...
    'ReadVariableNames', true, 'VariableNamesRange', 'A1', 'DataRange', 'A2');
T = standardizeMissing(T, 65535);      % 65535 = SplitLab "no value" flag
Q = strtrim(T.Manual);

splitRows = strcmp(Q,'Good')     | strcmp(Q,'Fair');
nullRows  = ismember(Q, {'Null','GoodNull','FairNull'});

%% 2) Null back-azimuth relative to the station mean fast axis
stations = unique(T.Station, 'stable');
delta = [];
stationsUsed = {};
nullTable = table();   % one row per null that enters the histogram
for s = 1:numel(stations)
    stn = stations{s};

    % Circular (axial) mean of the fast axes at this station
    phi = T.PhiEV_strike(splitRows & strcmp(T.Station, stn));
    phi = phi(~isnan(phi));
    if isempty(phi); continue; end
    meanPhi = atan2d(mean(sind(2*phi)), mean(cosd(2*phi))) / 2;

    rows = find(nullRows & strcmp(T.Station, stn) & ~isnan(T.Backazimuth));
    if isempty(rows); continue; end
    baz = T.Backazimuth(rows);

    d = mod(baz - meanPhi + 90, 180) - 90;   % range (-90, 90]
    delta = [delta; d]; %#ok<AGROW>
    stationsUsed{end+1} = stn; %#ok<SAGROW>

    nullTable = [nullTable; table(T.Station(rows), string(T.Date(rows)), T.Phase(rows), baz, ...
        repmat(mod(meanPhi, 180), numel(rows), 1), repmat(numel(phi), numel(rows), 1), abs(d), ...
        'VariableNames', {'Station','EventDate','Phase','NullBackazimuth_deg', ...
        'StationMeanFastAxis_deg','SplitsInMean','dBAZ_deg'})]; %#ok<AGROW>
end
absDelta = abs(delta);

% Save the dBAZ of every null in the histogram, smallest first
nullTable = sortrows(nullTable, 'dBAZ_deg');
xlsOut = fullfile(figDir, 'null_baz_vs_fast_axis.xlsx');
if exist(xlsOut, 'file'); delete(xlsOut); end
writetable(nullTable, xlsOut)
fprintf('Saved %s\n', xlsOut)

%% 3) Summary statistics
errPhi    = T.errPhiEV(splitRows);
medErrPhi = median(errPhi, 'omitnan');
nNulls    = numel(absDelta);
nWithin   = sum(absDelta < binWidth);

%% 4) Test against random angles within the observed ranges
bazRange = [min(nullTable.NullBackazimuth_deg), max(nullTable.NullBackazimuth_deg)];
phiMeans = unique(nullTable.StationMeanFastAxis_deg);
phiRange = [min(phiMeans), max(phiMeans)];

% Evaluate the double integral on a fine regular grid (cell midpoints)
nGrid  = 2000;
bazG   = bazRange(1) + ((1:nGrid) - 0.5) / nGrid * diff(bazRange);
phiG   = phiRange(1) + ((1:nGrid) - 0.5) / nGrid * diff(phiRange);
dRand  = abs(mod(bazG(:) - phiG + 90, 180) - 90);       % nGrid x nGrid
p0     = mean(dRand(:) < binWidth);                       % chance of one pair within 20 deg

% Binomial probabilities of 0..n nulls within 20 deg, and the one-sided p-value
kAll    = 0:nNulls;
pmf     = exp(gammaln(nNulls+1) - gammaln(kAll+1) - gammaln(nNulls-kAll+1) ...
              + kAll*log(p0) + (nNulls-kAll)*log(1-p0));
pValue  = sum(pmf(kAll >= nWithin));

% Distribution of dBAZ expected from random angles, in the histogram bins
edges        = unique([0:binWidth:90, 90]);   % last bin is narrower
fracObserved = histcounts(absDelta, edges) / nNulls;
fracRandom   = histcounts(dRand(:), edges) / numel(dRand);

summary = {
    sprintf('Null measurements: %d in total, %d at the %d stations that also have splits', ...
        sum(nullRows), nNulls, numel(stationsUsed))
    sprintf('Median fast-axis error of the Good/Fair splits: %.1f deg (n = %d)', ...
        medErrPhi, sum(~isnan(errPhi)))
    sprintf('Null back-azimuths: %.1f-%.1f deg (width %.1f deg)', bazRange, diff(bazRange))
    sprintf('Station-mean fast directions: %.1f-%.1f deg (width %.1f deg)', phiRange, diff(phiRange))
    sprintf('Observed: %d of %d nulls (%.0f%%) with dBAZ < %d deg; median dBAZ %.1f deg', ...
        nWithin, nNulls, 100*nWithin/nNulls, binWidth, median(absDelta))
    sprintf('Expected for random angles within these ranges: p0 = %.3f (%.1f of %d)', ...
        p0, p0*nNulls, nNulls)
    sprintf('One-sided binomial test, P(X >= %d): p = %.3f', nWithin, pValue)
};
fprintf('%s\n', summary{:});
txtOut = fullfile(figDir, 'null_baz_alignment_test.txt');
fid = fopen(txtOut, 'w'); fprintf(fid, '%s\n', summary{:}); fclose(fid);
fprintf('Saved %s\n', txtOut)

%% 5) Plot
fig = figure('Position', [100 100 1300 540]);
% font sizes (points)
fsTicks = 14;  fsLabels = 16;  fsLegend = 12;  fsPanel = 20;
cGray = [0.4 0.4 0.4];  cRand = [0.85 0.33 0.10];

% a) observed dBAZ distribution against the random expectation
ax1 = subplot(1,2,1);
histogram('BinEdges', edges, 'BinCounts', fracObserved, ...
    'FaceColor', cGray, 'EdgeColor', 'k', 'DisplayName', sprintf('Observed (n = %d)', nNulls))
hold on
stairs(edges, [fracRandom, fracRandom(end)], '-', 'Color', cRand, 'LineWidth', 2, ...
    'DisplayName', 'Random angles within observed ranges')
xline( 0, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Expected null (parallel, 0°)')
xline(90, 'b--', 'LineWidth', 1.5, 'DisplayName', 'Expected null (perp., 90°)')
xline(medErrPhi, 'k:', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('Median split \\phi error (%.0f°)', medErrPhi))
hold off
set(ax1, 'FontSize', fsTicks)
xlabel('\DeltaBAZ = |BAZ_{null} - \langle\phi_{EV}\rangle_{station}|(°)', 'FontSize', fsLabels)
ylabel('Fraction of nulls', 'FontSize', fsLabels)
legend('Location','northeast', 'FontSize', fsLegend)
grid on; box on
xlim([0 90])
set(gca, 'XTick', edges)
ylim([0 0.5]); set(gca, 'YTick', 0:0.1:0.5)
text(-0.09, 1.06, 'a)', 'Units','normalized', 'FontWeight','bold', 'FontSize',fsPanel, ...
    'VerticalAlignment','top')

% b) binomial probabilities of the number of nulls within 20 deg
ax2 = subplot(1,2,2);
bar(kAll, pmf, 1, 'FaceColor', [0.85 0.85 0.85], 'EdgeColor', [0.5 0.5 0.5], ...
    'DisplayName', sprintf('Random angles (p_0 = %.2f)', p0))
hold on
bar(kAll(kAll >= nWithin), pmf(kAll >= nWithin), 1, 'FaceColor', cRand, 'EdgeColor', [0.5 0.5 0.5], ...
    'FaceAlpha', 0.6, 'DisplayName', sprintf('P(X \\geq %d) = %.2f', nWithin, pValue))
xline(nWithin, 'k-', 'LineWidth', 2, 'DisplayName', sprintf('Observed: %d of %d', nWithin, nNulls))
hold off
set(ax2, 'FontSize', fsTicks)
xlabel(sprintf('Number of nulls with \\DeltaBAZ < %d° (of %d)', binWidth, nNulls), 'FontSize', fsLabels)
ylabel('Probability', 'FontSize', fsLabels)
legend('Location','northeast', 'FontSize', fsLegend)
grid on; box on
xlim([-0.5 nNulls+0.5])
text(-0.09, 1.06, 'b)', 'Units','normalized', 'FontWeight','bold', 'FontSize',fsPanel, ...
    'VerticalAlignment','top')

exportgraphics(fig, fullfile(figDir, 'null_baz_vs_fast_axis.pdf'), 'ContentType', 'vector')
fprintf('Saved %s\n', fullfile(figDir, 'null_baz_vs_fast_axis.pdf'))
