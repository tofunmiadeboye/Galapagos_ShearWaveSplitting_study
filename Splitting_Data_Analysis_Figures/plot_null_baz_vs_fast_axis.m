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
%  Input:   input/splitting_results.xlsx
%  Output:  figures/null_baz_vs_fast_axis.pdf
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
for s = 1:numel(stations)
    stn = stations{s};

    % Circular (axial) mean of the fast axes at this station
    phi = T.PhiEV_strike(splitRows & strcmp(T.Station, stn));
    phi = phi(~isnan(phi));
    if isempty(phi); continue; end
    meanPhi = atan2d(mean(sind(2*phi)), mean(cosd(2*phi))) / 2;

    baz = T.Backazimuth(nullRows & strcmp(T.Station, stn));
    baz = baz(~isnan(baz));
    if isempty(baz); continue; end

    delta = [delta; mod(baz - meanPhi + 90, 180) - 90]; %#ok<AGROW>  range (-90, 90]
    stationsUsed{end+1} = stn; %#ok<SAGROW>
end
absDelta = abs(delta);

%% 3) Summary statistics
errPhi    = T.errPhiEV(splitRows);
medErrPhi = median(errPhi, 'omitnan');
nWithin   = sum(absDelta < binWidth);

fprintf('Null measurements: %d in total, %d at the %d stations that also have splits\n', ...
    sum(nullRows), numel(absDelta), numel(stationsUsed))
fprintf('Median fast-axis error of the Good/Fair splits: %.1f deg (n = %d)\n', ...
    medErrPhi, sum(~isnan(errPhi)))
fprintf('Nulls with dBAZ < %d deg: %d of %d (%.0f%%)\n', ...
    binWidth, nWithin, numel(absDelta), 100*nWithin/numel(absDelta))

%% 4) Plot
fig = figure('Position', [100 100 600 400]);
% 90 is not a multiple of the bin width, so the last bin is narrower
edges = unique([0:binWidth:90, 90]);
histogram(absDelta, edges, 'Normalization', 'probability', ...
    'FaceColor', [0.4 0.4 0.4], 'EdgeColor', 'k', 'HandleVisibility', 'off')
xline( 0, 'r--', 'LineWidth', 1.5, 'DisplayName', 'Expected null (parallel, 0°)')
xline(90, 'b--', 'LineWidth', 1.5, 'DisplayName', 'Expected null (perp., 90°)')
xline(medErrPhi, 'k:', 'LineWidth', 1.5, ...
    'DisplayName', sprintf('Median split \\phi error (%.0f°)', medErrPhi))
xlabel('\DeltaBAZ = |BAZ_{null} - \langle\phi_{EV}\rangle_{station}|(°)')
ylabel('Fraction of nulls')
legend('Location','northeast')
grid on; box on
xlim([0 90])
set(gca, 'XTick', edges)
yl = ylim;
set(gca, 'YTick', 0:0.1:ceil(yl(2)*10)/10)

exportgraphics(fig, fullfile(figDir, 'null_baz_vs_fast_axis.pdf'), 'ContentType', 'vector')
fprintf('Saved %s\n', fullfile(figDir, 'null_baz_vs_fast_axis.pdf'))
