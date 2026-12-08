% make_cmt_catalogue.m
%
% Writes catalogue_cmt.txt, the earthquake list read by
% null_catalogue_test.m and split_catalogue_test.m. It uses the same
% Global CMT catalogue and the same date, magnitude and depth limits as
% the candidate earthquakes in the rest of the study (Figure S1,
% plot_event_histograms.m):
%   23 March 2023 - 4 July 2024, Mw 6.0-10.0, depth 0-1000 km.
% Distance and back-azimuth limits are applied later, per station, by the
% test scripts.
%
% Output format (same columns as the earlier catalogue.txt):
%   ID  YYYY-MM-DD  HH:MM  Mw  lat  lon  depth
%
% This code was written by Claude Opus 5.5 (Anthropic).
% It was checked and verified by ....

clear; clc;
cmtFile = fullfile('..', 'Splitting_Data_Analysis_Figures', 'input', 'harvardCMT.mat');
outFile = 'catalogue_cmt.txt';

load(cmtFile, 'cmt')
d = datenum(double(cmt.year), double(cmt.month), double(cmt.day));
keep = find(d >= datenum(2023, 3, 23) & d <= datenum(2024, 7, 4) & ...
            cmt.Mw >= 6.0 & cmt.Mw <= 10.0 & cmt.depth >= 0 & cmt.depth <= 1000);

fid = fopen(outFile, 'w');
for k = keep(:)'
    fprintf(fid, 'CMT%04d %04d-%02d-%02d %02d:%02d %.1f %.2f %.2f %.1f\n', k, ...
        cmt.year(k), cmt.month(k), cmt.day(k), cmt.hour(k), cmt.minute(k), ...
        cmt.Mw(k), cmt.lat(k), cmt.long(k), cmt.depth(k));
end
fclose(fid);
fprintf('Wrote %d Global CMT events to %s\n', numel(keep), outFile);
