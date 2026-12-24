%% Mean channel-by-frequency RMS amplitude maps per movement class
%
% Shows the trial-averaged channel x frequency RMS map (sqrt PSD, rest-baseline
% subtracted) for each of the eight movement classes (Extended Data Fig. 4a).
% Outlier trials are flagged on the high-gamma (>50 Hz) band; maps are shown
% over the full available frequency range.
%
% Input : data/PSDdata-<SUBJECT>.mat  (Spectra, Ylab, fb)
% Output: 3x3 panel figure of imagesc maps
%
% Requires: Statistics and Machine Learning Toolbox (prctile)

clearvars -except SUBJECT
clc

% Participant: set before running to override the default, e.g.
%   SUBJECT = 'P02';  class_psd_maps
if ~exist('SUBJECT', 'var'), SUBJECT = 'P01'; end   % 'P01' | 'P02'

load(fullfile('data', ['PSDdata-' SUBJECT '.mat']));   % -> Spectra, Ylab, fb

Preprocess_funy = @(Ylab) Ylab;
Preprocess_funx = @(Spectra) bsxfun(@minus, sqrt(Spectra), ...
    mean(sqrt(Spectra(:, :, Ylab == 100)), 3));   % RMS minus rest baseline

% Outlier trials flagged on the high-gamma band (98th percentile)
X_hg = permute(Preprocess_funx(Spectra(fb > 50, :, :)), [3 1 2]);
X_hg = X_hg(:, :);
no_id = max(abs(X_hg)') > prctile(max(abs(X_hg)'), 98);

%% Trial-averaged PSD maps (full 0-150 Hz band)
ylab = Preprocess_funy(Ylab);
X = Preprocess_funx(Spectra);
ylab(no_id) = [];
X(:, :, no_id) = [];

Title = {'LE', 'LH', 'RE', 'RH', 'LE&LH', 'LE&RE', 'LH&RH', 'RE&RH'};
indx = [101 102 103 104 121 122 125 126];
subp = [1 8 9 4 2 3 5 6];        % panel order within the 3x3 grid

figure('Position', [540,260,512.7,358.7]);
for conds = 1:length(indx)
    subplot(3, 3, subp(conds));
    imagesc(fb, 1:8, mean(X(:, :, ylab == indx(conds)), 3)', [-0.3, 0.3]);
    colormap(slanCM_palette('coolwarm'));
    xlim([0 150])
    axis off
    title(Title{conds}, 'FontSize', 9.5);
end
