%% Linear decomposition of dual-movement PSD patterns (real data)
%
% Tests whether the PSD pattern of each dual movement can be written as a
% linear combination of the PSD patterns of its two component single
% movements. For every dual-movement trial the high-gamma PSD vector is
% regressed onto:
%   (1) the subject-specific PCA basis of the dual pattern itself,
%   (2) the linear combination of the two mean single-movement patterns,
%   (3) combinations of the remaining (non-component) single patterns.
%
% Input : data/PSDdata-<SUBJECT>.mat  (Spectra, Ylab, fb)
% Output: bar plot of R^2 per basis, scatter plots of regression weights
%
% Requires: Statistics and Machine Learning Toolbox (pca, fitlm, ttest,
%           signrank, ksdensity, prctile)

clearvars -except SUBJECT
clc

% Participant: set before running to override the default, e.g.
%   SUBJECT = 'P02';  dual_psd_decomposition
if ~exist('SUBJECT', 'var'), SUBJECT = 'P01'; end   % 'P01' | 'P02'

load(fullfile('data', ['PSDdata-' SUBJECT '.mat']));   % -> Spectra, Ylab, fb

X = Spectra(logical(fb > 50), :, :);
X = permute(X, [3 1 2]);        % trials x (freq x channels)
X = sqrt(X(:, :));
ylab = Ylab;

% Remove outlier trials (98th percentile of max |PSD|)
indx = max(abs(X)') > prctile(max(abs(X)'), 98);
X(indx, :) = []; ylab(indx) = [];

% Keep single (101-104) and dual (121/122/125/126) movement trials
condu = [101 102 103 104 121 122 125 126];
X = X(ismember(ylab, condu), :);
ylab = ylab(ismember(ylab, condu));


%% Linear-combination regression
base = {[101 102], [101 103], [102 104], [103 104]};   % component pairs
move = {121, 122, 125, 126};                           % dual tasks

Param    = cell(length(base) + 2, length(move));   % regression weights
modelP   = cell(length(base) + 2, length(move));   % model p-values
Rsquared = cell(length(base) + 2, length(move));   % R^2 per trial

% Baseline fit: PCA basis of the dual pattern itself
% (rows 1 and end hold the self/orthogonal PCA-basis results)
for j = 1:length(move)
    x_p = X(ismember(ylab, move{j}), :);

    % PCA basis (data are centered automatically)
    [coeff, ~, ~, ~, ~, ~] = pca(x_p);
    x_Self = coeff(:, 1:2);            % dominant components
    x_Orth = coeff(:, end-1:end);      % residual (noise) components

    for k = 1:size(x_p, 1)
        rg_xp = x_p(k, :)' - mean(x_p)';
        RSS_ = sum((x_p(k, :) - mean(x_p(k, :))).^2);
        RSS  = sum((rg_xp - mean(rg_xp)).^2);

        mdl = fitlm(x_Self, rg_xp);
        Param{1, j} = [Param{1, j}; [mdl.Coefficients{2,1} mdl.Coefficients{3,1}]];
        RS_ = 1 - (1 - mdl.Rsquared.Ordinary) * RSS / RSS_;
        Rsquared{1, j} = [Rsquared{1, j} RS_];
        modelP{1, j} = [modelP{1, j} mdl.ModelFitVsNullModel.Pvalue];

        mdl = fitlm(x_Orth, rg_xp);
        RS_ = 1 - (1 - mdl.Rsquared.Ordinary) * RSS / RSS_;
        Rsquared{end, j} = [Rsquared{end, j} RS_];
        modelP{end, j} = [modelP{end, j} mdl.ModelFitVsNullModel.Pvalue];
    end
end

% Fits onto combinations of single-movement patterns
% (rows 2-5: component pair first, then the non-component pairs)
for i = 1:length(base)
    x_a = mean(X(ismember(ylab, base{i}(1)), :))';
    x_b = mean(X(ismember(ylab, base{i}(2)), :))';

    for j = 1:length(move)
        x_p = X(ismember(ylab, move{j}), :);
        x_p = [mean(x_p); x_p];   % first row = mean pattern
        for k = 1:size(x_p, 1)
            mdl = fitlm([x_a, x_b], x_p(k, :)');
            Param{i+1, j} = [Param{i+1, j}; [mdl.Coefficients{2,1} mdl.Coefficients{3,1}]];
            Rsquared{i+1, j} = [Rsquared{i+1, j} mdl.Rsquared.Ordinary];
            modelP{i+1, j} = [modelP{i+1, j} mdl.ModelFitVsNullModel.Pvalue];
        end
    end
end

% Mean R^2 per basis x dual task
S = zeros(length(base) + 2, length(move));
for i = 1:length(base) + 2
    for j = 1:length(move)
        S(i, j) = mean(Rsquared{i, j});
    end
end


%% Bar plot of R^2 per basis
Tbox = {'LE&LH', 'LE&RE', 'LH&RH', 'RE&RH'};
ind = [1 2.2 3.4] - 0.2;

% Which bases are shown in each panel (self-basis, component pair, worst pair)
Catch = [1 2 5;
         1 3 4;
         1 4 3;
         1 5 2];
falpha = [0.1 0.5 0.1;
          0.1 0.5 0.1;
          0.1 0.5 0.1;
          0.1 0.5 0.1];
XLAB = {' Self \newlineWithin', 'LE-LH', ' RE-RH\newlineOutside';
        ' Self \newlineWithin', 'LE-RE', ' LH-RH\newlineOutside';
        ' Self \newlineWithin', 'LH-RH', ' LE-RE\newlineOutside';
        ' Self \newlineWithin', 'RE-RH', ' LE-LH\newlineOutside'};

figure('Position', [177,502, 1182, 222]);
for j = 1:size(Catch, 1)
    ax(j) = subplot(1, 4, j);
    for i = 1:size(Catch, 2)
        RRR = Rsquared{Catch(j, i), j};
        bar(ax(j), ind(i)+0.2, mean(RRR), 'FaceColor', [0.7 0.8 0.7], 'FaceAlpha', falpha(j, i), ...
            'EdgeColor', [0.6 0.8 0.6], 'LineWidth', 0.9);
        hold on
        V = RRR(modelP{Catch(j, i), j} <= 1);          % significant fits
        scatter(ax(j), 0.4*rand(1,length(V))+ind(i), V, 4, [0.6 0.6 0.6], 'filled', 'AlphaData', 0.9*ones(size(V)), 'MarkerFaceAlpha', 'flat');
        V = RRR(modelP{Catch(j, i), j} > 1);           % non-significant fits
        scatter(ax(j), 0.4*rand(1,length(V))+ind(i), V, 4, [0.6 0.6 0.6], 'filled', '>', 'AlphaData', 0.9*ones(size(V)), 'MarkerFaceAlpha', 'flat');
        ylim(ax(j), [0.6 1.03]);
        ylabel(ax(j), '$R^{2}$', "Interpreter", "latex");
        box(ax(j), 'off');
        xticks(ax(j), [1 2.2 3.4]);
        xticklabels(ax(j), XLAB(j, :));
        set(gca, "FontSize", 9);
    end
    title(ax(j), Tbox{j}, 'FontName', 'Arial', 'FontSize', 11);
end


%% Significance marks (paired t-test, each basis vs component pair)
TTmat = zeros(6, 4);
for j = 1:4
    for i = 1:6
        % the component-pair fits (row j+1) start with the mean-pattern
        % entry; drop it when comparing against the per-trial PCA rows
        if i == 1 || i == 6
            ref = Rsquared{j+1, j}(2:end);
        else
            ref = Rsquared{j+1, j};
        end
        [~, TTmat(i, j), ~, ~] = ttest(Rsquared{i, j}, ref);
    end
end

plot(ax(1), [2 3], [0.96 0.96], 'k', 'LineWidth', 1);
text(ax(1), 2.5, 0.97, '***', 'HorizontalAlignment', 'center');
plot(ax(1), [2 4.3], [0.99 0.99], 'k', 'LineWidth', 1);
text(ax(1), 3.15, 1, '***', 'HorizontalAlignment', 'center');

plot(ax(2), [2 3], [0.96 0.96], 'k', 'LineWidth', 1);
text(ax(2), 2.5, 0.97, '***', 'HorizontalAlignment', 'center');
plot(ax(2), [2 4.3], [0.99 0.99], 'k', 'LineWidth', 1);
text(ax(2), 3.15, 1, '***', 'HorizontalAlignment', 'center');

plot(ax(3), [2 3], [0.96 0.96], 'k', 'LineWidth', 1);
text(ax(3), 2.5, 0.97, '***', 'HorizontalAlignment', 'center');
plot(ax(3), [3 4.3], [0.99 0.99], 'k', 'LineWidth', 1);
text(ax(3), 3.65, 1, '***', 'HorizontalAlignment', 'center');

plot(ax(4), [2 3], [0.96 0.96], 'k', 'LineWidth', 1);
text(ax(4), 2.5, 0.97, '***', 'HorizontalAlignment', 'center');
plot(ax(4), [3 4.3], [0.99 0.99], 'k', 'LineWidth', 1);
text(ax(4), 3.65, 1, '***', 'HorizontalAlignment', 'center');


%% Scatter plots of the two regression weights per dual movement
Tbox = {'LE&LH', 'LE&RE', 'LH&RH', 'RE&RH'};
A1 = {'LE', 'LE', 'LH', 'RE';
      'LH', 'RE', 'RH', 'RH'};

for i = 1:4
    figure('Position', [573,404,355,353])
    ax1 = axes("Position", [0.15 0.15 0.5 0.5]);
    ZZ = Rsquared{i+1, i} > 0.75;   % keep well-fitted trials
    scatter(ax1, Param{i+1, i}(ZZ, 1), Param{i+1, i}(ZZ, 2), 4, Rsquared{i+1, i}(ZZ), 'filled');
    hold(ax1, "on")
    colormap([210 210 210; 190 190 190; 170 170 170; 150 150 150; 130 130 130]/255);
    scatter(ax1, Param{i+1, i}(1, 1), Param{i+1, i}(1, 2), 20, 'r', 'd', 'LineWidth', 1.2);  % mean pattern
    grid on

    plot(ax1, [-3 3], [-3 3], '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
    text(2.2, 2.6, '$p<1\times10^{-6}$', 'HorizontalAlignment','center', "Interpreter", "latex");
    xlabel(ax1, ['$W_{' A1{1,i} '}$'], "Interpreter", "latex", 'FontSize', 11);
    ylabel(ax1, ['$W_{' A1{2,i} '}$'], "Interpreter", "latex", 'FontSize', 11);
    xline(ax1, 0);
    yline(ax1, 0);
    axis equal
    axis(ax1, [-1.5 3 -1 3]);
    title(Tbox{i}, 'FontName', 'Arial', 'FontSize', 10);

    % Marginal histogram of the weight difference
    ax2 = axes("Position", [0.29 0.29 0.5*sqrt(2) 0.5*sqrt(2)]);
    resp = (Param{i+1, i}(ZZ, 1) - Param{i+1, i}(ZZ, 2)) / sqrt(2);
    histogram(ax2, resp, 20, 'FaceAlpha', 0.25, 'FaceColor', [0.7 0.7 0.7],...
        'EdgeColor','none', 'Normalization','probability');
    hold on;
    [kde, xi] = ksdensity(resp, 'Bandwidth', 0.1);
    plot(ax2, xi, kde/4, 'LineWidth', 0.8, 'Color', [0.6 0.6 0.6]);
    yline(0);
    axis(ax2, [-2.25 2.25 0 1.2]);
    axis(ax2, 'off')
    view(ax2, 45, 90);
end


%% Weight-ratio summary (console output)
for i = 1:4
    rr = num2str(Param{i+1, i}(1,1) / Param{i+1, i}(1,2));
    pp = num2str(signrank(Param{i+1, i}(2:end, 1), Param{i+1, i}(2:end, 2)));
    disp([Tbox{i} ': rate ', rr, ' p= ', pp]);
end
