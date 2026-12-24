%% Demixed PCA (dPCA) of single- and dual-movement PSD patterns
%
% Computes a demixed PCA on the z-scored high-gamma PSD patterns of the
% four single movements, then projects:
%   (1) all single-movement trials onto the first two demixed axes,
%   (2) the four dual-movement conditions onto the same axes.
%
% Input : data/PSDdata-<SUBJECT>.mat  (Spectra, Ylab, fb)
% Output: scatter plots on the first two demixed PCs
%
% Requires: Statistics and Machine Learning Toolbox (zscore)

clearvars -except SUBJECT
clc

% Participant: set before running to override the default, e.g.
%   SUBJECT = 'P02';  movement_dpca
if ~exist('SUBJECT', 'var'), SUBJECT = 'P01'; end   % 'P01' | 'P02' (axis limits below are tuned for P01)

load(fullfile('data', ['PSDdata-' SUBJECT '.mat']));   % -> Spectra, Ylab, fb

freq_func      = @(X, fb) X(fb > 50, :, :);   % keep high-gamma band
Preprocess_funy = @(Ylab) Ylab;
Preprocess_funx = @(Spectra) bsxfun(@minus, sqrt(Spectra), ...
    mean(sqrt(Spectra(:, :, Ylab == 100)), 3));   % RMS minus rest baseline


%% dPCA of single movements
ylab = Preprocess_funy(Ylab);
X = Preprocess_funx(Spectra);
X = freq_func(X, fb);

X = permute(X, [3 1 2]);
X = X(:, :);                     % trials x (freq x channels)

[~, muX, stdX] = zscore(X);      % feature-wise mean/std over all loaded trials (incl. rest/dual)

condu = [101 102 103 104];       % LE, LH, RE, RH
X = X(ismember(ylab, condu), :);
X = bsxfun(@rdivide, bsxfun(@minus, X, muX), stdX);
ylab = ylab(ismember(ylab, condu));
ylab_s = ylab;

[W_single, V_single, explVar_single] = NEO_single_DPCA(X', ylab, condu);
X_mar = [mean(X(ylab==101, :)); mean(X(ylab==102, :)); ...
         mean(X(ylab==103, :)); mean(X(ylab==104, :))];


%% Project single movements onto the demixed axes
Cmp = slanCM_palette('movement');   % colors for LE / LH / RE / RH
Y_s = X * V_single(:, 1:2);

figure('Position', [573,503.7,310,254]);
ax = axes('Position', [0.15 0.15 0.8 0.8]);

for i = 1:4
    scatter(ax, Y_s(ylab==condu(i), 1), Y_s(ylab==condu(i), 2), 10, Cmp(i, :), 'filled', ...
        'AlphaData', 0.9*ones(1, sum(ylab==condu(i))), 'MarkerFaceAlpha', 'flat');
    hold(ax, 'on');
end

if strcmp(SUBJECT, 'P01')        % limits used in the manuscript (P01)
    xticks([-18 0 30]); yticks([-10 0 10]);
    axis([-18 30 -10 10]);
else
    axis tight
end
xlabel(ax, 'Single PC1', 'FontName', 'Arial');
ylabel(ax, 'Single PC2', 'FontName', 'Arial');


%% Project dual movements onto the same axes
Cmps = repmat([0.65 0.65 0.65], 4, 1);   % grey for the dual conditions

ylab = Preprocess_funy(Ylab);
X = Preprocess_funx(Spectra);
X = freq_func(X, fb);
X = permute(X, [3 1 2]);
X = X(:, :);

condu = [121 122 125 126];       % LE&LH, LE&RE, LH&RH, RE&RH
X = X(ismember(ylab, condu), :);
X = bsxfun(@rdivide, bsxfun(@minus, X, muX), stdX);
ylab = ylab(ismember(ylab, condu));

Tbox = {'LE&LH', 'LE&RE', 'LH&RH', 'RE&RH'};
fPos = {[0.01, 0.1, 0.24425, 0.7], [0.25525, 0.1, 0.24425, 0.7], ...
        [0.5005, 0.1, 0.24425, 0.7], [0.74575, 0.1, 0.24425, 0.7]};

figure('Position', [447,409,700,248], 'Color', [1 1 1]);
for i = 1:4
    ax(i) = axes('Position', fPos{i});
    Y{i} = squeeze(X(ylab==condu(i), :) * V_single(:, 1:2));
    scatter(ax(i), Y{i}(:, 1), Y{i}(:, 2), 8, Cmps(i, :), 'filled', ...
        'MarkerFaceAlpha', 0.85, 'LineWidth', 20);

    hold(ax(i), 'on');
    % single-movement 50% probability ellipses (chi2inv(0.5, 2))
    for j = [101 102 103 104]
        error_ellipse(Y_s(ylab_s==j, 1), Y_s(ylab_s==j, 2), ax(i), Cmp(j-100, :), 0.5);
    end

    if strcmp(SUBJECT, 'P01')    % limits used in the manuscript (P01)
        axis(ax(i), [-15 35 -10 10]);
        xticks([-15 0 35]); yticks([-8 0 6]);
    end
    axis off
    title(ax(i), Tbox{i}, 'FontName', 'Arial', 'FontSize', 11);
end
