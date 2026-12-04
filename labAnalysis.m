%% E51 Lab 4 - EEG relative band power by activity
% HOW TO USE
%   1. Name each recording  name_activity_rep.csv  e.g.  huyen_rest_1.csv,
%      huyen_math_2.csv, partner_read_3.csv  (muselsl record CSV files).
%   2. Put this script in the SAME folder as the CSV files.
%   3. Press Run.
% OUTPUT (saved in that folder)
%   lab4_all_trials.csv  - relative band power + ratios for every trial/channel
%   lab4_summary.csv     - mean and SD per activity and channel  (your report table)
%   lab4_stats.csv       - ANOVA p-values: do activities differ?
%   two figures: bar chart of band power, and average PSD per activity
% Needs the Signal Processing and Statistics toolboxes.

clear; close all; clc;

%% ---------------- Settings you might change ----------------
data_dir    = fileparts(mfilename('fullpath'));   % folder this script is in
if isempty(data_dir), data_dir = pwd; end
only_person = "";      % e.g. "huyen" to analyze one person only; "" = everyone
Fs          = 256;     % Muse 2 EEG sample rate (Hz)
trim_start  = 5;       % seconds dropped at the start of each recording
win_sec     = 2;       % window length (s) -> 0.5 Hz resolution
nfft        = 1024;
reject_factor = 3;     % drop a 2-s window if its peak-to-peak is more than
                       % this many times the channel's typical (median) window
                       % -> removes blinks/movement. Use Inf to turn off.
bad_contact_uV = 150;  % warn if a channel's typical window (after filtering)
                       % is bigger than this -> sensor probably not touching skin

lead        = ["TP9","AF7","AF8","TP10"];
band_names  = ["Delta","Theta","Alpha","Beta"];
band_ranges = [0.5 4; 4 8; 8 12; 12 30];
total_range = [0.5 30];

%% ---------------- Process every file ----------------
files = dir(fullfile(data_dir, '*.csv'));
files = files(~startsWith({files.name}, 'lab4_'));   % skip our own output files

T = table();
PSDs = []; psd_act = strings(0); psd_lead = strings(0); f = [];

L     = win_sec * Fs;
step  = L / 2;                 % 50% overlap
w     = hann(L);

for i = 1:numel(files)
    [~, base] = fileparts(files(i).name);
    parts = split(string(base), "_");
    if numel(parts) ~= 3 || isnan(str2double(parts(3)))
        warning('Skipping %s (name should be name_activity_rep.csv)', files(i).name);
        continue
    end
    person   = lower(parts(1));
    activity = lower(parts(2));
    rep      = str2double(parts(3));
    if only_person ~= "" && person ~= lower(only_person), continue; end

    M   = readmatrix(fullfile(data_dir, files(i).name));
    eeg = M(:, 2:5);                       % TP9, AF7, AF8, TP10
    eeg = eeg(all(~isnan(eeg), 2), :);
    % Band-pass 0.5-30 Hz so 60 Hz mains noise and high-frequency junk
    % don't count as "artifacts" when deciding which windows to keep
    [bf, af] = butter(4, [0.5 30] / (Fs/2), 'bandpass');
    eegf = filtfilt(bf, af, eeg);
    eeg  = eeg(round(trim_start*Fs)+1:end, :);
    eegf = eegf(round(trim_start*Fs)+1:end, :);
    starts = 1:step:(size(eeg,1) - L + 1);

    for k = 1:4
        x  = eeg(:, k);
        xf = eegf(:, k);
        ptp = arrayfun(@(s) max(xf(s:s+L-1)) - min(xf(s:s+L-1)), starts);
        typical = median(ptp);
        if typical > bad_contact_uV
            warning(['%s %s: typical signal is %.0f uV peak-to-peak - ' ...
                'poor sensor contact likely, treat this channel with caution'], ...
                files(i).name, lead(k), typical);
        end
        keep = ptp <= reject_factor * typical;
        P = [];
        for s = starts(keep)
            seg = x(s:s+L-1);
            seg = seg - mean(seg);
            [p, f] = periodogram(seg, w, nfft, Fs);
            P(:, end+1) = p; %#ok<AGROW>
        end
        if isempty(P)
            warning('%s %s: every window rejected', files(i).name, lead(k));
            continue
        end
        pxx = mean(P, 2);                  % Welch average of clean windows

        p_total = bandpower(pxx, f, total_range, 'psd');
        rel = zeros(1, 4);
        for b = 1:4
            rel(b) = bandpower(pxx, f, band_ranges(b,:), 'psd') / p_total;
        end

        newrow = table(person, activity, rep, lead(k), ...
            100*rel(1), 100*rel(2), 100*rel(3), 100*rel(4), ...
            rel(2)/rel(1), rel(3)/rel(1), rel(3)/rel(2), ...
            size(P,2), numel(starts), ...
            'VariableNames', {'Person','Activity','Rep','Lead', ...
            'Delta','Theta','Alpha','Beta', ...
            'ThetaDelta','AlphaDelta','AlphaTheta', ...
            'WindowsKept','WindowsTotal'});
        T = [T; newrow]; %#ok<AGROW>

        PSDs(:, end+1)  = pxx / p_total;   %#ok<AGROW> normalized PSD
        psd_act(end+1)  = activity;        %#ok<AGROW>
        psd_lead(end+1) = lead(k);         %#ok<AGROW>
    end
    fprintf('Processed %s\n', files(i).name);
end

if isempty(T), error('No usable files found in %s', data_dir); end

T.Activity = categorical(T.Activity);
T.Lead     = categorical(T.Lead, lead);    % keep TP9, AF7, AF8, TP10 order
acts = categories(T.Activity);
nA   = numel(acts);

%% ---------------- Report table: mean and SD ----------------
vars = ["Delta","Theta","Alpha","Beta","ThetaDelta","AlphaDelta","AlphaTheta"];
S = groupsummary(T, ["Lead","Activity"], ["mean","std"], vars);
disp('Mean and SD per channel and activity (band power in % of total):');
disp(S);

writetable(T, fullfile(data_dir, 'lab4_all_trials.csv'));
writetable(S, fullfile(data_dir, 'lab4_summary.csv'));

%% ---------------- Statistics: one-way ANOVA per channel/measure ----------------
% With 2 activities this is equivalent to a two-sample t-test.
n_tests = numel(lead) * numel(vars);
stats = table();
for k = 1:4
    for v = vars
        idx = T.Lead == lead(k);
        y   = T.(char(v))(idx);
        g   = removecats(T.Activity(idx));
        counts = countcats(g);
        if numel(counts) < 2 || any(counts < 2)
            if k == 1 && v == vars(1)
                fprintf(['\nStats skipped: need at least 2 activities with ' ...
                    'at least 2 repetitions each (have %s).\n'], mat2str(counts'));
            end
            continue
        end
        [p, ~, st] = anova1(y, g, 'off');
        stats = [stats; table(lead(k), v, p, p < 0.05, p < 0.05/n_tests, ...
            'VariableNames', {'Lead','Measure','p','Sig_p05','Sig_Bonferroni'})]; %#ok<AGROW>

        % Which pairs of activities differ (only if >2 activities and p<0.05)
        if nA > 2 && p < 0.05
            c = multcompare(st, 'Display', 'off');
            fprintf('\n%s %s (ANOVA p = %.4f) pairwise:\n', lead(k), v, p);
            for r = 1:size(c, 1)
                fprintf('   %-8s vs %-8s  p = %.4f\n', ...
                    st.gnames{c(r,1)}, st.gnames{c(r,2)}, c(r,6));
            end
        end
    end
end
disp(' ');
disp('ANOVA p-values (Sig_Bonferroni corrects for running many tests):');
disp(stats);
writetable(stats, fullfile(data_dir, 'lab4_stats.csv'));

%% ---------------- Figure 1: band power bar chart ----------------
figure('Name', 'Relative band power', 'Position', [100 100 1100 700]);
tiledlayout(2, 2);
for k = 1:4
    nexttile;
    Mn = zeros(4, nA); E = zeros(4, nA);
    for a = 1:nA
        idx = T.Lead == lead(k) & T.Activity == acts{a};
        for b = 1:4
            vals = T.(char(band_names(b)))(idx);
            Mn(b, a) = mean(vals);
            E(b, a)  = std(vals);
        end
    end
    hb = bar(Mn); hold on;
    for a = 1:nA
        errorbar(hb(a).XEndPoints, Mn(:, a), E(:, a), 'k', 'LineStyle', 'none');
    end
    set(gca, 'XTickLabel', band_names);
    ylabel('Relative power (% of total)');
    title(sprintf('Lead %s', lead(k)));
    legend(hb, acts, 'Location', 'northeast'); grid on;
end
sgtitle('Mean relative band power by activity (error bars = 1 SD)');

%% ---------------- Figure 2: average normalized PSD ----------------
figure('Name', 'PSD by activity', 'Position', [150 150 1100 700]);
tiledlayout(2, 2);
for k = 1:4
    nexttile; hold on;
    for a = 1:nA
        idx = psd_lead == lead(k) & psd_act == string(acts{a});
        if any(idx)
            plot(f, 10*log10(mean(PSDs(:, idx), 2)), 'LineWidth', 1.5, ...
                'DisplayName', acts{a});
        end
    end
    for e = [0.5 4 8 12 30]
        xline(e, '--', 'HandleVisibility', 'off');
    end
    xlim([0 35]); grid on;
    xlabel('Frequency (Hz)'); ylabel('Normalized PSD (dB/Hz)');
    title(sprintf('Lead %s', lead(k)));
    legend('show', 'Location', 'northeast');
end
sgtitle('Average normalized PSD by activity (dashed = band edges)');

fprintf('\nDone. Results saved in %s\n', data_dir);