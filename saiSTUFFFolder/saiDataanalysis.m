function results = eegLab4(data_dir, varargin)
%EEGLAB4  E51 Lab 4 - EEG relative band power by activity (modular version)
%
%   eegLab4                 analyze every Muse CSV in the CURRENT folder (pwd)
%   eegLab4('pick')         choose the folder in a dialog box
%   eegLab4('C:\path\to\folder')   analyze that folder
%   eegLab4(folder, 'reject_factor', 4, 'only_person', "huyen")   change settings
%
%   Files: muselsl CSVs (columns timestamps, TP9, AF7, AF8, TP10, ...).
%   Name them name_activity_rep.csv (e.g. huyen_eyesclosed_2.csv) so trials
%   are grouped by activity. Any other EEG CSV is still analyzed, using its
%   file name as the activity. CSVs without TP9/AF7/AF8/TP10 columns are skipped.
%
%   Output goes to a "lab4_results" folder inside the data folder:
%     lab4_all_trials.csv, lab4_summary.csv, lab4_stats.csv,
%     band_power.png, psd.png
%   results = struct with fields trials, summary, stats, psd, cfg.
%
%   Put eegLab4.m anywhere on your MATLAB path (or in the folder you run it from).
%   Needs the Signal Processing and Statistics toolboxes.

    % ---------- where is the data? ----------
    if nargin < 1 || isempty(data_dir)
        data_dir = pwd;
    elseif strcmpi(data_dir, 'pick')
        data_dir = uigetdir(pwd, 'Choose the folder with your EEG CSV files');
        if isequal(data_dir, 0), disp('No folder chosen.'); results = []; return; end
    end
    data_dir = char(data_dir);
    if ~isfolder(data_dir), error('Folder not found: %s', data_dir); end

    cfg = defaultConfig(varargin{:});
    out_dir = fullfile(data_dir, cfg.out_folder);
    if ~isfolder(out_dir), mkdir(out_dir); end
    fprintf('Analyzing EEG files in %s\n\n', data_dir);

    % ---------- pipeline ----------
    files          = findEEGFiles(data_dir, cfg);
    [T, psd]       = processAllFiles(files, cfg);
    S              = summarizeTrials(T, cfg);
    stats          = runStats(T, cfg);

    writetable(T,     fullfile(out_dir, 'lab4_all_trials.csv'));
    writetable(S,     fullfile(out_dir, 'lab4_summary.csv'));
    writetable(stats, fullfile(out_dir, 'lab4_stats.csv'));

    f1 = plotBandPower(T, cfg);
    f2 = plotPSD(psd, cfg);
    exportgraphics(f1, fullfile(out_dir, 'band_power.png'), 'Resolution', 200);
    exportgraphics(f2, fullfile(out_dir, 'psd.png'),        'Resolution', 200);

    fprintf('\nDone. Results saved in %s\n', out_dir);
    results = struct('trials', T, 'summary', S, 'stats', stats, ...
                     'psd', psd, 'cfg', cfg);
end


%% ===================== settings =====================
function cfg = defaultConfig(varargin)
    cfg.Fs             = 256;      % Muse 2 EEG sample rate (Hz)
    cfg.trim_start     = 5;        % seconds dropped at the start of each file
    cfg.win_sec        = 2;        % window length (s) -> 0.5 Hz resolution
    cfg.nfft           = 1024;
    cfg.reject_factor  = 3;        % drop windows > this x the channel's median peak-to-peak
    cfg.bad_contact_uV = 150;      % warn if typical filtered window exceeds this
    cfg.only_person    = "";       % e.g. "huyen"; "" = everyone
    cfg.leads          = ["TP9", "AF7", "AF8", "TP10"];
    cfg.band_names     = ["Delta", "Theta", "Alpha", "Beta"];
    cfg.band_ranges    = [0.5 4; 4 8; 8 12; 12 30];
    cfg.total_range    = [0.5 30];
    cfg.out_folder     = 'lab4_results';

    % name-value overrides, e.g. 'reject_factor', 4
    for i = 1:2:numel(varargin)
        name = char(varargin{i});
        if ~isfield(cfg, name), error('Unknown setting: %s', name); end
        cfg.(name) = varargin{i+1};
    end
end


%% ===================== find files =====================
function files = findEEGFiles(data_dir, cfg)
% Every CSV in the folder that has the four EEG channel columns.
    listing = dir(fullfile(data_dir, '*.csv'));
    files = struct('path', {}, 'name', {}, 'person', {}, 'activity', {}, 'rep', {});
    for i = 1:numel(listing)
        p = fullfile(listing(i).folder, listing(i).name);
        opts = detectImportOptions(p, 'VariableNamingRule', 'preserve');
        if ~all(ismember(cfg.leads, string(opts.VariableNames)))
            fprintf('Skipping %s (no TP9/AF7/AF8/TP10 columns)\n', listing(i).name);
            continue
        end
        [person, activity, rep] = parseName(listing(i).name);
        if cfg.only_person ~= "" && person ~= lower(string(cfg.only_person)), continue; end
        files(end+1) = struct('path', p, 'name', listing(i).name, ...
            'person', person, 'activity', activity, 'rep', rep); %#ok<AGROW>
    end
    if isempty(files), error('No EEG CSV files found in %s', data_dir); end
end

function [person, activity, rep] = parseName(fname)
% name_activity_rep.csv -> parts; anything else -> activity = file name
    [~, base] = fileparts(fname);
    parts = split(string(base), "_");
    if numel(parts) == 3 && ~isnan(str2double(parts(3)))
        person   = lower(parts(1));
        activity = lower(parts(2));
        rep      = str2double(parts(3));
    else
        person   = "unknown";
        activity = lower(string(base));
        rep      = 1;
    end
end


%% ===================== process =====================
function [T, psd] = processAllFiles(files, cfg)
    T = table();
    psd = struct('f', [], 'P', [], 'activity', strings(0), 'lead', strings(0));
    for i = 1:numel(files)
        eeg = loadEEG(files(i).path, cfg);
        for k = 1:numel(cfg.leads)
            [pxx, f, nKept, nTotal] = cleanWelchPSD(eeg(:, k), cfg, files(i).name, cfg.leads(k));
            if isempty(pxx), continue; end
            [rel, ratios] = bandPowers(pxx, f, cfg);

            T = [T; table(files(i).person, files(i).activity, files(i).rep, cfg.leads(k), ...
                100*rel(1), 100*rel(2), 100*rel(3), 100*rel(4), ...
                ratios(1), ratios(2), ratios(3), nKept, nTotal, ...
                'VariableNames', {'Person', 'Activity', 'Rep', 'Lead', ...
                'Delta', 'Theta', 'Alpha', 'Beta', ...
                'ThetaDelta', 'AlphaDelta', 'AlphaTheta', ...
                'WindowsKept', 'WindowsTotal'})]; %#ok<AGROW>

            psd.f = f;
            psd.P(:, end+1)       = pxx / bandpower(pxx, f, cfg.total_range, 'psd');
            psd.activity(end+1)   = files(i).activity;
            psd.lead(end+1)       = cfg.leads(k);
        end
        fprintf('Processed %s\n', files(i).name);
    end
    if isempty(T), error('No usable data after processing.'); end
    T.Activity = categorical(T.Activity);
    T.Lead     = categorical(T.Lead, cfg.leads);
end

function eeg = loadEEG(path, cfg)
% Read the four channels by column name, drop NaN rows.
    D = readtable(path, 'VariableNamingRule', 'preserve');
    eeg = zeros(height(D), numel(cfg.leads));
    for k = 1:numel(cfg.leads)
        eeg(:, k) = D.(char(cfg.leads(k)));
    end
    eeg = eeg(all(~isnan(eeg), 2), :);
end

function [pxx, f, nKept, nTotal] = cleanWelchPSD(x, cfg, fname, leadName)
% Welch PSD from 2-s Hann windows (50% overlap), skipping artifact windows.
% Artifacts are judged on a 0.5-30 Hz filtered copy so mains noise doesn't count.
    Fs = cfg.Fs;
    L = cfg.win_sec * Fs;  step = L / 2;  w = hann(L);
    [bf, af] = butter(4, [0.5 30] / (Fs/2), 'bandpass');
    xf = filtfilt(bf, af, x);
    n0 = round(cfg.trim_start * Fs) + 1;
    x = x(n0:end);  xf = xf(n0:end);

    starts = 1:step:(numel(x) - L + 1);
    nTotal = numel(starts);
    ptp = arrayfun(@(s) max(xf(s:s+L-1)) - min(xf(s:s+L-1)), starts);
    typical = median(ptp);
    if typical > cfg.bad_contact_uV
        warning('%s %s: typical signal %.0f uV peak-to-peak - poor contact or heavy artifact', ...
            fname, leadName, typical);
    end
    keep = ptp <= cfg.reject_factor * typical;

    P = [];  f = [];
    for s = starts(keep)
        seg = x(s:s+L-1);
        [p, f] = periodogram(seg - mean(seg), w, cfg.nfft, Fs);
        P(:, end+1) = p; %#ok<AGROW>
    end
    nKept = size(P, 2);
    if nKept == 0
        warning('%s %s: every window rejected', fname, leadName);
        pxx = [];
    else
        pxx = mean(P, 2);
    end
end

function [rel, ratios] = bandPowers(pxx, f, cfg)
% Relative band power (fraction of total) and theta/delta, alpha/delta, alpha/theta.
    p_total = bandpower(pxx, f, cfg.total_range, 'psd');
    nb = size(cfg.band_ranges, 1);
    rel = zeros(1, nb);
    for b = 1:nb
        rel(b) = bandpower(pxx, f, cfg.band_ranges(b, :), 'psd') / p_total;
    end
    ratios = [rel(2)/rel(1), rel(3)/rel(1), rel(3)/rel(2)];
end


%% ===================== summary + stats =====================
function S = summarizeTrials(T, ~)
    vars = ["Delta", "Theta", "Alpha", "Beta", "ThetaDelta", "AlphaDelta", "AlphaTheta"];
    S = groupsummary(T, ["Lead", "Activity"], ["mean", "std"], vars);
    disp('Mean and SD per channel and activity (band power in % of total):');
    disp(S);
end

function stats = runStats(T, cfg)
% One-way ANOVA per channel and measure (= t-test with 2 activities).
    vars = ["Delta", "Theta", "Alpha", "Beta", "ThetaDelta", "AlphaDelta", "AlphaTheta"];
    n_tests = numel(cfg.leads) * numel(vars);
    stats = table();
    for k = 1:numel(cfg.leads)
        idx = T.Lead == cfg.leads(k);
        g = removecats(T.Activity(idx));
        counts = countcats(g);
        if numel(counts) < 2 || any(counts < 2)
            fprintf('%s: stats skipped (need >= 2 activities with >= 2 trials each; have %s)\n', ...
                cfg.leads(k), mat2str(counts'));
            continue
        end
        for v = vars
            y = T.(char(v))(idx);
            [p, ~, st] = anova1(y, g, 'off');
            stats = [stats; table(cfg.leads(k), v, p, p < 0.05, p < 0.05/n_tests, ...
                'VariableNames', {'Lead', 'Measure', 'p', 'Sig_p05', 'Sig_Bonferroni'})]; %#ok<AGROW>
            if numel(counts) > 2 && p < 0.05
                c = multcompare(st, 'Display', 'off');
                fprintf('%s %s (p = %.4f) pairwise:\n', cfg.leads(k), v, p);
                for r = 1:size(c, 1)
                    fprintf('   %-10s vs %-10s p = %.4f\n', st.gnames{c(r,1)}, st.gnames{c(r,2)}, c(r,6));
                end
            end
        end
    end
    if height(stats) > 0
        disp('ANOVA p-values (Sig_Bonferroni corrects for running many tests):');
        disp(stats);
    end
end


%% ===================== plots =====================
function fig = plotBandPower(T, cfg)
    acts = categories(T.Activity);  nA = numel(acts);  nb = numel(cfg.band_names);
    fig = figure('Name', 'Relative band power', 'Position', [100 100 1100 700]);
    tiledlayout(fig, 2, 2);
    for k = 1:numel(cfg.leads)
        ax = nexttile;
        Mn = zeros(nb, nA);  E = zeros(nb, nA);
        for a = 1:nA
            idx = T.Lead == cfg.leads(k) & T.Activity == acts{a};
            for b = 1:nb
                vals = T.(char(cfg.band_names(b)))(idx);
                Mn(b, a) = mean(vals);  E(b, a) = std(vals);
            end
        end
        hb = bar(ax, Mn);  hold(ax, 'on');
        for a = 1:nA
            errorbar(ax, hb(a).XEndPoints, Mn(:, a), E(:, a), 'k', 'LineStyle', 'none');
        end
        set(ax, 'XTickLabel', cfg.band_names);
        ylabel(ax, 'Relative power (% of total)');
        title(ax, sprintf('Lead %s', cfg.leads(k)));
        legend(ax, hb, acts, 'Location', 'northeast');  grid(ax, 'on');
    end
    sgtitle(fig, 'Mean relative band power by activity (error bars = 1 SD)');
end

function fig = plotPSD(psd, cfg)
    acts = unique(psd.activity, 'stable');
    fig = figure('Name', 'PSD by activity', 'Position', [150 150 1100 700]);
    tiledlayout(fig, 2, 2);
    for k = 1:numel(cfg.leads)
        ax = nexttile;  hold(ax, 'on');
        for a = 1:numel(acts)
            idx = psd.lead == cfg.leads(k) & psd.activity == acts(a);
            if any(idx)
                plot(ax, psd.f, 10*log10(mean(psd.P(:, idx), 2)), 'LineWidth', 1.5, ...
                    'DisplayName', acts(a));
            end
        end
        for e = [cfg.band_ranges(:, 1); cfg.total_range(2)]'
            xline(ax, e, '--', 'HandleVisibility', 'off');
        end
        xlim(ax, [0 35]);  grid(ax, 'on');
        xlabel(ax, 'Frequency (Hz)');  ylabel(ax, 'Normalized PSD (dB/Hz)');
        title(ax, sprintf('Lead %s', cfg.leads(k)));
        legend(ax, 'show', 'Location', 'northeast');
    end
    sgtitle(fig, 'Average normalized PSD by activity (dashed = band edges)');
end