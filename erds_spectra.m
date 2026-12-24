%% Movement-related power spectral changes (ERDS / SNR spectra)
%
% For each participant, shows the task-related SNR spectrum of channel CH3
% (responsive to both contralateral and ipsilateral effectors, as in the
% manuscript) for the four single movements:
%   SNR = 10*log10(PSD_movement) - 10*log10(PSD_rest)
% Rest and movement trials strictly alternate in the data, so SNR is
% computed within each rest/movement trial pair. Shaded bands mark the
% alpha, beta, low- and high-gamma ranges; filled areas around the traces
% are 99% confidence intervals across trials.
%
% An optional section at the end shows the HG RMS time courses.
% It requires data/HGseqdata-<SUBJECT>.mat, which is NOT part
% of this public release; the section is skipped if the files are missing.
%
% Input : data/PSDdata-P01.mat, data/PSDdata-P02.mat
% Output: one figure per participant (top: elbow, bottom: hand)
%
% Requires: Statistics and Machine Learning Toolbox (not needed for the
%           ERDS panel itself)

clearvars -except SUBJECT
clc

SUBJECTS = {'P01', 'P02'};


%% ERDS spectra
for s = 1:numel(SUBJECTS)
    plot_erds(SUBJECTS{s});
end


%% HG RMS time courses - optional, needs non-public data
for s = 1:numel(SUBJECTS)
    hg_file = fullfile('data', ['HGseqdata-' SUBJECTS{s} '.mat']);
    if exist(hg_file, 'file')
        plot_hg_seq(hg_file, SUBJECTS{s});
    else
        fprintf('HGseqdata for %s not found - skipping the HG time-course panel.\n', SUBJECTS{s});
    end
end


%% Local functions
function plot_erds(subj)
    load(fullfile('data', ['PSDdata-' subj '.mat']));   % Spectra, Ylab, fb

    % Rest/movement trials alternate; SNR within each trial pair
    ylab = Ylab(2:2:end);
    spectra = 10*log10(Spectra(:, :, 2:2:end)) - 10*log10(Spectra(:, :, 1:2:end));

    condu = [101 102 103 104];
    spectra = spectra(:, :, ismember(ylab, condu));
    ylab = ylab(ismember(ylab, condu));

    x = fb';
    Bands = {x(logical((x > 7) .* (x <= 16))), ...
             x(logical((x > 14) .* (x <= 32))), ...
             x(logical((x > 30) .* (x <= 51))), ...
             x(logical((x > 50) .* (x < 200)))};

    BDColor = [0.3176    0.5882    0.8039;    % alpha band shading
               0.4902    0.7961    0.8000;    % beta
               0.5765    0.7686    0.4902;    % low gamma
               0.9805    0.7031    0.6797];   % high gamma

    % plot order is LE, RE, LH, RH
    Cmp = slanCM_palette('movement');            % LE / LH / RE / RH
    Color = [Cmp(1, :); Cmp(3, :); Cmp(2, :); Cmp(4, :)];
    bdname = {'$\alpha$', '$\beta$', 'low $\gamma$', 'high $\gamma$'};

    % CH3 is the channel used in the manuscript; adjust if needed
    CH = 3;

    Cod = {ylab==101, ylab==103, ylab==102, ylab==104};

    figure('Position', [281.67,383.6,263,470], 'Name', ['ERDS ' subj]);
    upb = 6;
    for i = 1:4
        ax(i) = subplot(2, 1, round(i/2));
        X = squeeze(mean(spectra(:, CH, Cod{i}), 2))';   % trials x freq
        yem = mean(X);
        yes = std(X) / sqrt(size(X, 1)) * 2.576;         % 99% CI

        if (i == 1) || (i == 3)                           % band shading (left panel of each row)
            for jj = 1:4
                bands = Bands{jj};
                yu = upb*ones(1, length(bands));
                yl = (0.75*upb)*ones(1, length(bands));
                fill([bands fliplr(bands)], [yu fliplr(yl)], BDColor(jj, :), 'linestyle', 'none', 'FaceAlpha', 0.4);
                text(mean(bands(bands<150))-3*jj, 0.91*upb, bdname{jj}, 'FontSize', 10, 'Interpreter', 'latex');
                hold on
            end
        end

        yline(0, 'LineWidth', 1.5);
        plot(x, yem, 'color', Color(i, :), 'LineWidth', 1.5);
        xticks([0 25 50 75 100 125 150])
        fill([x fliplr(x)], [yem+yes fliplr(yem-yes)], Color(i, :), 'linestyle', 'none', 'FaceAlpha', 0.3);

        box off
        axis([5 150 -upb upb]);
        yticks([-upb 0 upb]);
        xlabel('Freq (Hz)', 'FontName', 'Arial');
        ylabel('SNR (10lg \muV^{2}/Hz)', 'FontName', 'Arial');
    end
end


function plot_hg_seq(hgfile, subj)
    S = load(hgfile);
    tmin = -1; tmax = 4;
    Scalingp = S.Scalingp;  Ylab = S.Ylab;
    if isfield(S, 'time')
        time = S.time(:);
    else
        time = linspace(tmin, tmax, size(Scalingp, 2))';
    end

    % sqrt amplitude, baseline-corrected with the pre-stimulus window
    X = bsxfun(@minus, sqrt(Scalingp), mean(sqrt(Scalingp(:, 1:1000, :, :)), 2));
    ylab = Ylab;

    % remove outlier trials
    indx = max(X, [], [2 3]);
    X(indx > 21, :, :) = [];
    ylab(indx > 21) = [];

    Cmp = slanCM_palette('movement');   % LE / LH / RE / RH

    % representative channels (as in the original analysis; adjust if needed)
    CH_SHOW = [4 7];

    figure('Position', [331, 460, 540, 206], 'Name', ['HGseq ' subj]);
    for i = CH_SHOW
        j = round(i / numel(CH_SHOW) + 0.5);
        if j > 2, j = 2; end
        ax = subplot(1, 2, j);
        for c = [101 102 103 104]
            x_m = squeeze(mean(X(ylab==c, :, i)));
            x_v = squeeze(std(X(ylab==c, :, i)) / sqrt(sum(ylab==c)));
            plot(ax, time, x_m, 'Color', Cmp(c-100, :), 'LineWidth', 1);
            fill(ax, [time fliplr(time)], [x_m-x_v fliplr(x_m+x_v)], Cmp(c-100, :), 'linestyle', 'none', 'FaceAlpha', 0.2);
            hold(ax, 'on')
        end
        axis(ax, [tmin tmax -3 12]);
        xline(ax, 0, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
        yline(ax, 0);
        xline(ax, 2.5, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
        yticks(ax, [-3 0 12]);
        xlabel(ax, 'time (s)', 'FontSize', 10, 'FontName', 'Arial');
        ylabel(ax, 'HG RMS Amp (a.u.)', 'FontSize', 10, 'FontName', 'Arial');
        title(ax, ['CH' num2str(i)], 'FontName', 'Arial');
        box(ax, 'off');
    end
end
