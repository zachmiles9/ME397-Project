%% digitizePumpCurves.m  (pump_selection_spec.tex Sec. 3)
% Digitizes the full-speed pump curves of the four catalog pumps from the data sheets in this
% folder and writes pumps.csv, the input of the pump-selection step in ../coldPlateStudy.m.
% This script is standalone: coldPlateStudy.m only reads pumps.csv. Rerun it only to re-digitize.
%
% Method, per pump:
%  1. Get the chart as pixels: the embedded JPEG (pdfimages, native resolution) for the raster
%     charts (Pierburg CWA50, CWA100; EMP WP32), a 600 dpi render (pdftoppm) of the vector chart
%     (Davies Craig EBP15). Both tools ship with MiKTeX / poppler and must be on the PATH.
%  2. Calibrate both axes from the detected gridlines: the expected number of uniformly spaced
%     lines is found and mapped to the axis range printed on the chart.
%  3. Trace the curve's centerline column by column, by color (CWA50 green, CWA100 purple,
%     WP32 light blue) or, for the black EBP15 curves, by line thickness with the dashed
%     gridline columns skipped. Each curve is tracked from its left end to the nearest run in
%     the next column, which steps past labels and legend samples.
%  4. Sample 13 points from the first to the last traced flow (shut-off where the chart shows
%     it, run-out = the end of the curve) and write them with the source conditions.
%  5. Save digitized/<pump>_check.png: the chart with the sampled points, for visual checking.
%
% Sources (pump_selection_spec.tex [1]-[4]):
%  EBP15  EWP.pdf, Davies Craig catalogue p. 15, "EBP Performance Curve @ 13.0V Actual":
%         pressure [kPa] and current [A] vs. flow [L/min]; test fluid not stated.
%  CWA50  CWA50_EN.pdf p. 2, flow diagram @ 80 C, 12.5 V, water/glycol 50/50: pressure [bar].
%  CWA100 CWA100_EN.pdf p. 2, same conditions, curve "CWA100-2 @ 12.5V".
%  WP32   WP32-Water-Pump-2021-1.pdf p. 2, metric chart, curve "4600 RPM 14v 25a" (12 V model):
%         normalized static pressure rise [kPa] vs. flow [LPM]; test fluid not stated.
%
% Run from any folder:  >> run('pump-datasheets/digitizePumpCurves.m')

clear; close all;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
outDir = fullfile(here, 'digitized');
if ~exist(outDir, 'dir'), mkdir(outDir); end
tmp = tempname;  mkdir(tmp);  cleanTmp = onCleanup(@() rmdir(tmp, 's'));

nPts = 13;            % sampled points per curve (spec: at least 8)
recs = {};

% ---- Pierburg CWA50 and CWA100 (same chart layout: 0-60 L/min, 0-1.80 bar) --------------------
cwa = {"CWA50", "CWA50_EN.pdf", [30 145 60]; "CWA100", "CWA100_EN.pdf", [115 15 115]};
for k = 1:size(cwa, 1)
    A = embeddedImage(fullfile(here, cwa{k, 2}), 2, [1900 1111], tmp);
    [gx, gy] = greyGrid(A);
    cal = calibrate(gx, gy, 31, 19, [0 60], [0 1.80]);            % gridlines every 2 L/min, 0.10 bar
    mask = colorMask(A, cwa{k, 3}, 70);
    tr = traceCurve(mask, cal, "left");
    [Q, Y] = samplePoints(tr, cal, nPts);
    recs{end+1} = pointTable(cwa{k, 1}, Q, 100*Y, 12.5, "50/50 water-glycol", 80, ...
        "full (PWM max), 12.5 V", NaN(nPts, 1));                                          %#ok<SAGROW>
    checkImage(A, cal, tr, Q, Y, sprintf('%s: %s p. 2, traced points', cwa{k, 1}, cwa{k, 2}), ...
        fullfile(outDir, cwa{k, 1} + "_check.png"));
end

% ---- EMP WP32, 12 V model (0-140 LPM, 0-200 kPa) -----------------------------------------------
A = embeddedImage(fullfile(here, "WP32-Water-Pump-2021-1.pdf"), 2, [978 700], tmp);
[gx, gy] = greyGrid(A);
cal = calibrate(gx, gy, 8, 11, [0 140], [0 200]);                  % gridlines every 20 LPM, 20 kPa
mask = colorMask(A, [160 195 232], 40) & saturation(A) > 40;
tr = traceCurve(mask, cal, "left");
[Q, Y] = samplePoints(tr, cal, nPts);
recs{end+1} = pointTable("WP32", Q, Y, 14, "not stated", NaN, "4600 rpm (14 V, 25 A curve)", NaN(nPts, 1));
checkImage(A, cal, tr, Q, Y, 'WP32: WP32-Water-Pump-2021-1.pdf p. 2 (metric), 14 V curve, traced points', ...
    fullfile(outDir, "WP32_check.png"));

% ---- Davies Craig EBP15 (vector chart: 0-20 L/min, 0-20 kPa, current 0-1.2 A) -------------------
A = renderCrop(fullfile(here, "EWP.pdf"), 1, 600, [2480 3300 2130 1300], tmp);
g = mean(double(A), 3);
dark = g < 90 & saturation(A) < 40;
[gx, gy] = gridPeaks(dark, 0.25, 6);
cal = calibrate(gx, gy, 9, 11, [0 20], [0 20]);                    % dashed lines every 2.5 L/min, 2 kPa
[trP, trI] = traceTwoBlackCurves(dark, cal);
[Q, Yp] = samplePoints(trP, cal, nPts);
Ycur = sampleAt(trI, cal, Q)/20*1.2;                               % right axis: 0-1.2 A over the 0-20 kPa span
recs{end+1} = pointTable("EBP15", Q, Yp, 13.0, "not stated", NaN, "full (13.0 V)", Ycur);
checkImage(A, cal, trP, Q, Yp, 'EBP15: EWP.pdf (catalogue p. 15), pressure (circles) and current (squares)', ...
    fullfile(outDir, "EBP15_check.png"), trI, Ycur/1.2*20);

% ---- Write -----------------------------------------------------------------------------------------
T = vertcat(recs{:});
T.flow_Lmin = round(T.flow_Lmin, 3);  T.dp_kPa = round(T.dp_kPa, 3);  T.current_A = round(T.current_A, 4);
writetable(T, fullfile(here, 'pumps.csv'));
fprintf('Wrote %d points (%d pumps) to %s\n', height(T), numel(unique(T.pump)), fullfile(here, 'pumps.csv'));
for pmp = unique(T.pump, 'stable')'
    t = T(T.pump == pmp, :);
    fprintf('  %-6s %5.2f-%6.2f L/min, %6.2f-%6.2f kPa\n', pmp, min(t.flow_Lmin), max(t.flow_Lmin), ...
        min(t.dp_kPa), max(t.dp_kPa));
end


%% ===========================================================================
%  Helpers
%  ===========================================================================

function T = pointTable(pump, Q, dp, V, fluid, TC, speed, I)
% One pump's sampled points in the CSV layout of the spec (Sec. 3), plus the current where given.
n = numel(Q);
T = table(repmat(string(pump), n, 1), repmat("full speed", n, 1), Q(:), dp(:), repmat(V, n, 1), ...
    repmat(string(fluid), n, 1), repmat(TC, n, 1), repmat(string(speed), n, 1), I(:), ...
    'VariableNames', {'pump', 'curve', 'flow_Lmin', 'dp_kPa', 'V', 'fluid', 'T_C', 'speed', 'current_A'});
end

function A = embeddedImage(pdf, page, sz, tmp)
% The embedded image of size sz = [width height] on one page, at native resolution (pdfimages -j).
pdf = asciiCopy(pdf, tmp);
stem = fullfile(tmp, 'img');
cmd = sprintf('pdfimages -f %d -l %d -j "%s" "%s"', page, page, pdf, stem);
[st, out] = system(cmd);
if st ~= 0, error('digitize:tools', 'pdfimages failed (is poppler/MiKTeX on the PATH?): %s', out); end
f = dir([stem '*']);
A = [];
for i = 1:numel(f)
    try
        B = imread(fullfile(f(i).folder, f(i).name));
    catch
        continue
    end
    if size(B, 2) == sz(1) && size(B, 1) == sz(2) && size(B, 3) == 3, A = B; end
end
delete([stem '*']);
if isempty(A), error('digitize:image', 'No %d x %d RGB image on page %d of %s.', sz(1), sz(2), page, pdf); end
end

function A = renderCrop(pdf, page, dpi, box, tmp)
% A pdftoppm render of one page at dpi, cropped to box = [x y w h] in pixels at that dpi.
pdf = asciiCopy(pdf, tmp);
stem = fullfile(tmp, 'page');
cmd = sprintf('pdftoppm -r %d -f %d -l %d -x %d -y %d -W %d -H %d -png "%s" "%s"', dpi, page, page, ...
    box(1), box(2), box(3), box(4), pdf, stem);
[st, out] = system(cmd);
if st ~= 0, error('digitize:tools', 'pdftoppm failed (is poppler/MiKTeX on the PATH?): %s', out); end
f = dir([stem '*.png']);
A = imread(fullfile(f(1).folder, f(1).name));
delete([stem '*']);
end

function f = asciiCopy(pdf, tmp)
% The command-line tools get the file through cmd.exe, which mangles non-ASCII paths (this
% folder's path contains a "mu"), so they read a copy in the temporary folder.
f = fullfile(tmp, 'source.pdf');
copyfile(pdf, f, 'f');
end

function s = saturation(A)
A = double(A);
s = max(A, [], 3) - min(A, [], 3);
end

function m = colorMask(A, rgb, tol)
% Pixels within tol (Euclidean, 0-255 scale) of the curve color.
A = double(A);
d = sqrt((A(:, :, 1) - rgb(1)).^2 + (A(:, :, 2) - rgb(2)).^2 + (A(:, :, 3) - rgb(3)).^2);
m = d < tol;
end

function [gx, gy] = greyGrid(A)
% Light-grey, unsaturated gridline pixels -> candidate gridline columns and rows.
g = mean(double(A), 3);
grey = saturation(A) < 25 & g > 120 & g < 236;
[gx, gy] = gridPeaks(grey, 0.25, 4);
end

function [gx, gy] = gridPeaks(mask, frac, mergeTol)
% Columns / rows where the mask covers more than frac of the image, local maxima merged within
% mergeTol pixels.
gx = peaks1(sum(mask, 1), frac*size(mask, 1), mergeTol);
gy = peaks1(sum(mask, 2)', frac*size(mask, 2), mergeTol);
end

function p = peaks1(v, thr, mergeTol)
i = find(v > thr & v >= [v(2:end) 0] & v >= [0 v(1:end-1)]);
p = [];
while ~isempty(i)
    grp = i(i - i(1) <= mergeTol);
    p(end+1) = mean(grp);                                    %#ok<AGROW>
    i = i(numel(grp)+1:end);
end
end

function cal = calibrate(gx, gy, nx, ny, xr, yr)
% Pick the run of nx (ny) uniformly spaced lines among the candidates and map its first and
% last line to the axis range xr (yr). Rows grow downward, so y decreases with the row.
cx = uniformRun(gx, nx);  cy = uniformRun(gy, ny);
cal.c0 = cx(1);  cal.c1 = cx(end);  cal.r0 = cy(end);  cal.r1 = cy(1);
cal.xr = xr;  cal.yr = yr;
cal.x = @(c) xr(1) + (c - cal.c0)/(cal.c1 - cal.c0)*(xr(2) - xr(1));
cal.y = @(r) yr(1) + (cal.r0 - r)/(cal.r0 - cal.r1)*(yr(2) - yr(1));
cal.col = @(x) cal.c0 + (x - xr(1))/(xr(2) - xr(1))*(cal.c1 - cal.c0);
cal.row = @(y) cal.r0 - (y - yr(1))/(yr(2) - yr(1))*(cal.r0 - cal.r1);
cal.spacing = [mean(diff(cx)), mean(diff(cy))];
end

function c = uniformRun(p, n)
best = Inf;  c = [];
for i = 1:numel(p) - n + 1
    q = p(i:i+n-1);  d = diff(q);
    e = std(d)/mean(d);
    if e < best, best = e;  c = q; end
end
if isempty(c) || best > 0.02
    error('digitize:grid', 'Found no %d uniformly spaced gridlines (best spread %.3f).', n, best);
end
end

function runs = columnRuns(mask, c, minLen)
% Centers and lengths of the vertical runs of mask in column c (length >= minLen).
v = [false; mask(:, c); false];
s = find(diff(v) == 1);  e = find(diff(v) == -1) - 1;
len = e - s + 1;  keep = len >= minLen;
runs = [(s(keep) + e(keep))/2, len(keep)];
end

function tr = traceCurve(mask, cal, ~)
% Track one curve from its leftmost column inside the plot to the right: in each column take the
% run nearest the prediction (last center + local slope); stop after a gap of 15 columns.
c0 = ceil(cal.c0) + 2;  c1 = floor(cal.c1) - 2;
r0 = floor(cal.r1) - 2;  r1 = ceil(cal.r0) + 2;                    % rows of the plot area
m = false(size(mask));  m(r0:r1, c0:c1) = mask(r0:r1, c0:c1);
first = find(any(m, 1), 1);
runs = columnRuns(m, first, 2);
[~, i] = max(runs(:, 2));
cols = first;  rows = runs(i, 1);  gap = 0;
for c = first + 1:c1
    runs = columnRuns(m, c, 2);
    k = numel(rows);
    if k >= 6, slope = (rows(k) - rows(k - 5))/(cols(k) - cols(k - 5)); else, slope = 0; end
    pred = rows(k) + slope*(c - cols(k));
    if isempty(runs), gap = gap + 1;  if gap > 15, break; end, continue; end
    [d, j] = min(abs(runs(:, 1) - pred));
    if d > 12, gap = gap + 1;  if gap > 15, break; end, continue; end
    cols(end+1) = c;  rows(end+1) = runs(j, 1);  gap = 0;        %#ok<AGROW>
end
tr = struct('cols', cols(:), 'rows', rows(:));
end

function [trP, trI] = traceTwoBlackCurves(dark, cal)
% EBP15: two thick black curves (pressure falling, current rising) that cross once, on a chart
% with thin dashed gridlines. Thin horizontal dashes are removed by a run-length filter; the
% columns of the vertical dashed lines and the frame are skipped. Both curves are tracked from the
% left edge; where their runs merge (the crossing) neither is measured.
c0 = round(cal.c0);  c1 = round(cal.c1);
vlines = round(cal.c0 + (0:8)*(cal.c1 - cal.c0)/8);
skip = false(1, size(dark, 2));
for v = vlines, skip(max(1, v - 5):min(end, v + 5)) = true; end
r0 = round(cal.r1) + 4;  r1 = round(cal.r0) - 4;                    % inside the frame
m = false(size(dark));  m(r0:r1, :) = dark(r0:r1, :);
minLen = 5;                                                          % curves are ~8-10 px thick
start = find(~skip & (1:size(dark, 2)) > c0, 1);
runs = columnRuns(m, start, minLen);
if size(runs, 1) < 2, error('digitize:ebp', 'Expected two curves at the left edge of the EBP15 chart.'); end
[~, o] = sort(runs(:, 1));  runs = runs(o, :);
P = struct('cols', start, 'rows', runs(1, 1));                     % pressure starts high (top)
I = struct('cols', start, 'rows', runs(end, 1));                   % current starts lower
gapP = 0;  gapI = 0;
for c = start + 1:c1 - 6
    if skip(c), continue; end
    runs = columnRuns(m, c, minLen);
    pP = predict(P, c);  pI = predict(I, c);
    if isempty(runs), gapP = gapP + 1;  gapI = gapI + 1;  if min(gapP, gapI) > 40, break; end, continue; end
    [dP, jP] = min(abs(runs(:, 1) - pP));  [dI, jI] = min(abs(runs(:, 1) - pI));
    if jP == jI && abs(pP - pI) < 2*runs(jP, 2), continue; end     % merged at the crossing
    if dP < 12 && gapP <= 40, P.cols(end+1) = c;  P.rows(end+1) = runs(jP, 1);  gapP = 0; else, gapP = gapP + 1; end
    if dI < 12 && gapI <= 40, I.cols(end+1) = c;  I.rows(end+1) = runs(jI, 1);  gapI = 0; else, gapI = gapI + 1; end
end
trP = struct('cols', P.cols(:), 'rows', P.rows(:));
trI = struct('cols', I.cols(:), 'rows', I.rows(:));
end

function r = predict(T, c)
k = numel(T.rows);
if k >= 20, slope = (T.rows(k) - T.rows(k - 19))/(T.cols(k) - T.cols(k - 19)); else, slope = 0; end
r = T.rows(k) + slope*(c - T.cols(k));
end

function [Q, Y] = samplePoints(tr, cal, n)
% n points evenly spaced in flow from the first to the last traced column.
Q = linspace(cal.x(tr.cols(1)), cal.x(tr.cols(end)), n)';
Y = sampleAt(tr, cal, Q);
if cal.x(tr.cols(1)) < 0.02*diff(cal.xr), Q(1) = 0; end           % curve starts at the axis: shut-off
end

function Y = sampleAt(tr, cal, Q)
% Centerline value at each flow Q: mean of the traced centers within +-3 columns, else linear
% interpolation (or end extrapolation over the nearest 30 traced columns).
Y = zeros(size(Q));
for i = 1:numel(Q)
    c = cal.col(Q(i));
    near = abs(tr.cols - c) <= 3;
    if any(near)
        r = mean(tr.rows(near));
    elseif c < tr.cols(1) || c > tr.cols(end)
        if c < tr.cols(1), k = 1:min(30, numel(tr.cols)); else, k = max(1, numel(tr.cols) - 29):numel(tr.cols); end
        pc = polyfit(tr.cols(k), tr.rows(k), 1);  r = polyval(pc, c);
    else
        r = interp1(tr.cols, tr.rows, c);
    end
    Y(i) = cal.y(r);
end
end

function checkImage(A, cal, tr, Q, Y, ttl, file, tr2, Y2)
% The chart with the traced centerline (thin) and the sampled points (circles; squares for a
% second curve), plus the calibrated plot frame.
fig = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1400 round(1400*size(A, 1)/size(A, 2)) + 60]);
ax = axes(fig, 'Position', [0 0 1 0.94]);
imshow(A, 'Parent', ax);  hold(ax, 'on');
plot(ax, [cal.c0 cal.c1 cal.c1 cal.c0 cal.c0], [cal.r0 cal.r0 cal.r1 cal.r1 cal.r0], '-', 'Color', [0.9 0.1 0.1], 'LineWidth', 0.75);
plot(ax, tr.cols, tr.rows, '-', 'Color', [0.9 0.1 0.1], 'LineWidth', 0.5);
plot(ax, cal.col(Q), cal.row(Y), 'o', 'MarkerSize', 9, 'MarkerEdgeColor', [0.9 0.1 0.1], 'LineWidth', 1.5);
if nargin > 7
    plot(ax, tr2.cols, tr2.rows, '-', 'Color', [0.1 0.3 0.9], 'LineWidth', 0.5);
    plot(ax, cal.col(Q), cal.row(Y2), 's', 'MarkerSize', 9, 'MarkerEdgeColor', [0.1 0.3 0.9], 'LineWidth', 1.5);
end
title(ax, ttl, 'Interpreter', 'none', 'Color', 'k', 'Visible', 'on');
exportgraphics(fig, file, 'Resolution', 110);
close(fig);
end
