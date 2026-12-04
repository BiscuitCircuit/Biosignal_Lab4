%% makeReportTablePDF.m - E51 Lab 4 report tables as PDF / PNG
% Reads lab4_summary.csv and lab4_stats.csv (made by labAnalysis.m) and
% draws two report-ready tables:
%   Table 1: mean ± SD band power and ratios for each activity and channel
%   Table 2: ANOVA p-values (* p<0.05, ** significant after Bonferroni, bold)
% HOW TO USE: run labAnalysis.m first, put this script in the same folder,
% press Run.
% OUTPUT: Lab4_Tables.pdf (both tables, one per page),
%         Lab4_Table1.png and Lab4_Table2.png (to paste into your report)
% Needs MATLAB R2021b or newer (exportgraphics with 'Append').

clear; close all; clc;

data_dir = fileparts(mfilename('fullpath'));
if isempty(data_dir), data_dir = pwd; end

%% ---------------- Settings ----------------
% Nicer activity names for the report (edit to match your file names)
old_names  = ["rest",        "eyesclosed",  "eyesopen",          "math"];
new_names  = ["Eyes closed", "Eyes closed", "Eyes open (video)", "Mental math"];
lead_order = ["TP9", "AF7", "AF8", "TP10"];

%% ================= TABLE 1: mean ± SD =================
S = readtable(fullfile(data_dir, 'lab4_summary.csv'), 'TextType', 'string');

act = S.Activity;
for i = 1:numel(old_names)
    act(act == old_names(i)) = new_names(i);
end
[~, lead_idx] = ismember(S.Lead, lead_order);
[~, ord] = sortrows(table(act, lead_idx));
S = S(ord, :);  act = act(ord);

pm1 = @(m, s) compose("%.1f ± %.1f", m, s);     % band power: 1 decimal
pm2 = @(m, s) compose("%.2f ± %.2f", m, s);     % ratios: 2 decimals
C1 = [act, S.Lead, ...
      pm1(S.mean_Delta, S.std_Delta), pm1(S.mean_Theta, S.std_Theta), ...
      pm1(S.mean_Alpha, S.std_Alpha), pm1(S.mean_Beta,  S.std_Beta), ...
      pm2(S.mean_ThetaDelta, S.std_ThetaDelta), ...
      pm2(S.mean_AlphaDelta, S.std_AlphaDelta), ...
      pm2(S.mean_AlphaTheta, S.std_AlphaTheta)];
hdr1 = ["Activity", "Channel", "Delta (%)", "Theta (%)", "Alpha (%)", "Beta (%)", ...
        "\theta/\delta", "\alpha/\delta", "\alpha/\theta"];

% shade every other activity block so the two conditions are easy to tell apart
acts_in_order = unique(act, 'stable');
shade1 = find(ismember(act, acts_in_order(2:2:end)))';

n_per = max(S.GroupCount);
f1 = drawTableFigure(hdr1, C1, [1.5 0.8 1.1 1 1 1.1 1.1 1.1 1.1], 10, ...
    false(size(C1)), shade1, ...
    sprintf(['Table 1. Relative EEG band power (%% of 0.5–30 Hz total) and ' ...
    'band ratios, mean ± SD (n = %d trials per condition)'], n_per), ...
    ['Bands: \delta 0.5–4, \theta 4–8, \alpha 8–12, \beta 12–30 Hz. Welch PSD ' ...
    '(2-s Hann windows, 50% overlap), artifact windows removed. ' ...
    'Ratios computed per trial, then averaged.']);

pdf_file = fullfile(data_dir, 'Lab4_Tables.pdf');
if isfile(pdf_file), delete(pdf_file); end
exportgraphics(f1, pdf_file, 'ContentType', 'vector');
exportgraphics(f1, fullfile(data_dir, 'Lab4_Table1.png'), 'Resolution', 300);

%% ================= TABLE 2: p-values =================
stats_file = fullfile(data_dir, 'lab4_stats.csv');
P = table();
if isfile(stats_file)
    P = readtable(stats_file, 'TextType', 'string');
end

if height(P) > 0
    n_tests = height(P);
    thr = 0.05 / n_tests;
    measures = ["Delta", "Theta", "Alpha", "Beta", "ThetaDelta", "AlphaDelta", "AlphaTheta"];
    labels   = ["Delta", "Theta", "Alpha", "Beta", "\theta/\delta", "\alpha/\delta", "\alpha/\theta"];

    C2   = strings(numel(measures), numel(lead_order) + 1);
    bold = false(size(C2));
    C2(:, 1) = labels';
    for r = 1:numel(measures)
        for c = 1:numel(lead_order)
            hit = P.Lead == lead_order(c) & P.Measure == measures(r);
            if ~any(hit), continue; end
            p = P.p(hit);
            txt = sprintf('%.4f', p);
            if p < thr
                txt = [txt ' **']; bold(r, c+1) = true;
            elseif p < 0.05
                txt = [txt ' *'];
            end
            C2(r, c+1) = txt;
        end
    end

    f2 = drawTableFigure(["Measure", lead_order], C2, [1 1 1 1 1], 6.5, ...
        bold, [], ...
        'Table 2. One-way ANOVA p-values between activities', ...
        sprintf('* p < 0.05;   ** p < %.4f (Bonferroni-corrected for %d tests, shown in bold)', ...
        thr, n_tests));

    exportgraphics(f2, pdf_file, 'ContentType', 'vector', 'Append', true);
    exportgraphics(f2, fullfile(data_dir, 'Lab4_Table2.png'), 'Resolution', 300);
else
    disp('lab4_stats.csv is empty or missing - only Table 1 was made.');
end

fprintf('Saved Lab4_Tables.pdf and PNGs in %s\n', data_dir);


%% ================= helper: draw a table as a figure =================
function fig = drawTableFigure(hdr, C, colW, width_in, bold, shadeRows, ttl, note)
% hdr: 1 x nC header strings (TeX allowed, e.g. \alpha)
% C:   nR x nC cell text;  colW: relative column widths
% bold: nR x nC logical;  shadeRows: data rows to shade grey
    nR = size(C, 1) + 1;              % + header row
    nC = numel(hdr);
    row_h  = 0.28;                    % inches per row
    height_in = nR * row_h + 0.9;     % room for title and note

    fig = figure('Color', 'w', 'Units', 'inches', ...
                 'Position', [1 1 width_in height_in]);
    top = 1 - 0.45 / height_in;
    bot = 0.45 / height_in;
    ax = axes(fig, 'Position', [0.02 bot 0.96 top - bot]);
    axis(ax, [0 1 0 nR]);
    set(ax, 'YDir', 'reverse', 'Visible', 'off');
    hold(ax, 'on');

    x = [0 cumsum(colW / sum(colW))];
    grid_col = [0.6 0.6 0.6];

    % backgrounds: header + shaded rows
    patch(ax, [0 1 1 0], [0 0 1 1], [0.91 0.91 0.91], 'EdgeColor', 'none');
    for r = shadeRows
        patch(ax, [0 1 1 0], [r r r+1 r+1], [0.965 0.965 0.965], 'EdgeColor', 'none');
    end

    % grid lines
    for r = 0:nR
        plot(ax, [0 1], [r r], 'Color', grid_col, 'LineWidth', 0.5);
    end
    for c = 1:nC + 1
        plot(ax, [x(c) x(c)], [0 nR], 'Color', grid_col, 'LineWidth', 0.5);
    end

    % text
    for c = 1:nC
        xc = (x(c) + x(c+1)) / 2;
        text(ax, xc, 0.5, hdr(c), 'HorizontalAlignment', 'center', ...
            'FontWeight', 'bold', 'FontSize', 9, 'Interpreter', 'tex');
        for r = 1:nR - 1
            fw = 'normal';
            if bold(r, c), fw = 'bold'; end
            interp = 'none';
            if contains(C(r, c), "\"), interp = 'tex'; end   % Greek labels
            text(ax, xc, r + 0.5, C(r, c), 'HorizontalAlignment', 'center', ...
                'FontWeight', fw, 'FontSize', 9, 'Interpreter', interp);
        end
    end

    % title above, note below
    text(ax, 0, -0.75, ttl, 'FontWeight', 'bold', 'FontSize', 10, ...
        'Interpreter', 'none', 'VerticalAlignment', 'middle');
    text(ax, 0, nR + 0.7, note, 'FontSize', 7.5, 'Interpreter', 'tex', ...
        'VerticalAlignment', 'middle');
end