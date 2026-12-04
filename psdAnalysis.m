
%% EEG PSD analysis for ONE Muse 2 recording (Lab 4)
% 1. Put this file in the same folder as your CSV.
% 2. Change the filename below to your file.
% 3. Press Run.
 
clear; close all; clc;
 
filename = 'huyen_eyesclosed_1.csv';    % <-- CHANGE THIS to your file name
 
fs        = 256;                          % Muse 2 EEG sample rate (Hz)
channels  = {'TP9','AF7','AF8','TP10'};
bandNames = {'Delta','Theta','Alpha','Beta','Gamma'};
bandEdges = [0.5 4; 4 8; 8 13; 13 30; 30 50];   % gamma capped at 50 Hz
winLen    = 2*fs;                         % 2 s windows
 
%% 1. Load the data
T = readtable(filename);
X = zeros(height(T), 4);
for c = 1:4
    X(:,c) = T.(channels{c});
end
X = X(all(isfinite(X),2) & any(X~=0,2), :);   % drop empty/zero samples
t = (0:size(X,1)-1)/fs;
fprintf('Loaded %s: %.1f seconds of data\n', filename, t(end));
 
%% 2. Filter: 0.5-50 Hz bandpass + 60 Hz notch
[b,a] = butter(4, [0.5 50]/(fs/2), 'bandpass');
Xf = filtfilt(b, a, X);
[b,a] = butter(2, [58 62]/(fs/2), 'stop');
Xf = filtfilt(b, a, Xf);
 
%% 3. Remove blinks/movement, separately for each channel
% Each 2 s window's peak-to-peak is compared to that channel's typical (median)
% peak-to-peak. Windows more than 3x the typical value are blinks/movement.
nWin = floor(size(Xf,1)/winLen);
pp = zeros(nWin, 4);
for w = 1:nWin
    seg = Xf((w-1)*winLen+1 : w*winLen, :);
    pp(w,:) = max(seg) - min(seg);
end
medPP = median(pp);
keepWin = pp < 3*medPP;            % nWin x 4 logical
 
fprintf('\nChannel   typical p-p (uV)   windows kept\n');
for c = 1:4
    flag = '';
    if medPP(c) > 200, flag = '  <-- very noisy: probably poor skin contact'; end
    fprintf('%-6s    %8.1f           %2d of %d%s\n', channels{c}, medPP(c), sum(keepWin(:,c)), nWin, flag);
end
fprintf('(Clean EEG is usually ~20-100 uV peak-to-peak.)\n\n');
 
% Plot raw vs filtered signal so you can see the cleanup
figure('Name','Time signal','Position',[100 100 1000 700]);
for c = 1:4
    subplot(4,1,c);
    plot(t, X(:,c) - mean(X(:,c)), 'Color', [0.7 0.7 0.7]); hold on;
    plot(t, Xf(:,c), 'b');
    ylabel([channels{c} ' (\muV)']); grid on;
    if c == 1, legend('raw (mean removed)','filtered'); title(filename, 'Interpreter','none'); end
end
xlabel('Time (s)');
 
%% 4. PSD with Welch's method (2 s Hamming windows, 50% overlap, 0.5 Hz resolution)
pxx = [];
for c = 1:4
    idx = find(keepWin(:,c));
    if numel(idx) < 2
        error('Channel %s has fewer than 2 clean windows. Re-record with better contact.', channels{c});
    end
    % Average the PSD of each clean 2 s window (Welch-style)
    Pc = 0;
    for w = idx'
        seg = Xf((w-1)*winLen+1 : w*winLen, c);
        [p, f] = pwelch(seg, hamming(winLen), winLen/2, winLen, fs);
        Pc = Pc + p;
    end
    pxx(:,c) = Pc / numel(idx); %#ok<SAGROW>
end
 
figure('Name','PSD','Position',[150 150 1000 700]);
for c = 1:4
    subplot(2,2,c);
    semilogy(f, pxx(:,c), 'LineWidth', 1.3); grid on; xlim([0.5 50]);
    xline([4 8 13 30], '--', {'\theta','\alpha','\beta','\gamma'});
    title(channels{c}); xlabel('Frequency (Hz)'); ylabel('PSD (\muV^2/Hz)');
end
sgtitle(['EEG power spectral density - ' filename], 'Interpreter','none');
saveas(gcf, ['psd_' erase(filename,'.csv') '.png']);
 
%% 5. Band powers for each channel (absolute and relative)
absP = zeros(5,4);
relP = zeros(5,4);
for c = 1:4
    total = bandpower(pxx(:,c), f, [0.5 50], 'psd');
    for bnd = 1:5
        absP(bnd,c) = bandpower(pxx(:,c), f, bandEdges(bnd,:), 'psd');
        relP(bnd,c) = absP(bnd,c) / total;
    end
end
 
results = array2table(relP, 'VariableNames', channels, 'RowNames', bandNames);
results.Mean = mean(relP, 2);
disp('Relative band power (fraction of total 0.5-50 Hz power):');
disp(results);
writetable(results, ['bandpower_' erase(filename,'.csv') '.csv'], 'WriteRowNames', true);
 
figure('Name','Band power');
bar(categorical(bandNames, bandNames), relP);
legend(channels, 'Location','northeast'); grid on;
ylabel('Relative power'); title(['Relative band power - ' filename], 'Interpreter','none');
saveas(gcf, ['bandpower_' erase(filename,'.csv') '.png']);
 
[~, iMax] = max(results.Mean);
fprintf('\nStrongest band overall: %s (%.0f%% of power)\n', bandNames{iMax}, 100*results.Mean(iMax));