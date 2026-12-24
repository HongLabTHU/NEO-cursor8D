%% Cross-validated classification of PSD patterns
%
% Trains a regularized linear discriminant (80/20 random splits, 100
% repetitions) on log10 PSD features for:
%   (1) single movements only (Rest + 4 classes),
%   (2) single + dual movements merged into 4 movement groups.
% Displays the average confusion matrices and the corresponding
% population-vector diagram.
%
% Input : data/PSDdata-<SUBJECT>.mat  (Spectra, Ylab, fb)
% Output: two confusion-matrix figures + population-vector diagram
%
% Requires: Statistics and Machine Learning Toolbox (fitcdiscr,
%           confusionmat, randsample)

clearvars -except SUBJECT
clc

% Participant: set before running to override the default, e.g.
%   SUBJECT = 'P02';  decoding_confusion_matrices
if ~exist('SUBJECT', 'var'), SUBJECT = 'P01'; end   % 'P01' | 'P02'

load(fullfile('data', ['PSDdata-' SUBJECT '.mat']));   % -> Spectra, Ylab, fb

% Trial indices to discard (flagged bad trials in the original analysis)
if strcmp(SUBJECT, 'P01')
    indx = [];
else
    indx = [29 164 627 857 858 1025 1026 1527 1528];
end


%% (1) Single movements only (Rest + LE/LH/RE/RH)
ylab = Ylab;
X = permute(log10(Spectra), [3 1 2]);   X = X(:, :);
X(indx, :) = []; ylab(indx) = [];

condu = [100 101 102 103 104];
X = X(ismember(ylab, condu), :);
ylab = ylab(ismember(ylab, condu));
[macroF1, macroACC, C_sg4D] = cross_vaild(X, ylab, 100);
disp(macroACC)

figure('Position', [573,477,235,227]);
imagesc(C_sg4D, [0 1.0]);
colormap(slanCM_palette('greys'));
xticklabels('');
yticklabels('');
title(['Cross-Validated ACC ' num2str(macroACC(1), '%.3f')]);
set(gca, 'TickDir', 'none')


%% (2) Single + dual movements merged into 4 movement groups
ylab = Ylab;
X = permute(log10(Spectra), [3 1 2]);   X = X(:, :);
X(indx, :) = []; ylab(indx) = [];

% Merge each dual class into one of its component single classes
% (subject-specific mapping used in the original analysis)
if strcmp(SUBJECT, 'P01')
    ylab(ylab==122) = 101;
    ylab(ylab==121) = 102;
    ylab(ylab==125) = 102;
    ylab(ylab==126) = 104;
else
    ylab(ylab==122) = 103;
    ylab(ylab==126) = 103;
    ylab(ylab==125) = 104;
    ylab(ylab==121) = 102;
end

condu = [100 101 102 103 104];
X = X(ismember(ylab, condu), :);
ylab = ylab(ismember(ylab, condu));
[macroF1, macroACC, C_sd4D] = cross_vaild(X, ylab, 100);
disp(macroACC)

figure('Position', [573,477,235,227]);
imagesc(C_sd4D, [0 1.0]);
colormap(slanCM_palette('greys'));
xticklabels('');
yticklabels('');
title(['Cross-Validated ACC ' num2str(macroACC(1), '%.3f')]);
set(gca, 'TickDir', 'none')


%% Population-vector diagram of the 4 movement directions
Cmp = [0.9922    0.6824    0.4196; % LE
       0.9020    0.3333    0.0510; % LH
       0.6196    0.7922    0.8824; % RE
       0.1922    0.5098    0.7412; % RH
       0.8398    0.1680    0.1641; % LE&LH
       0.7305    0.8320    0.5898;
       0.4660    0.6740    0.1880;
       0.0902    0.7451    0.8118];

Pv = [-sqrt(2)  sqrt(2);
      -sqrt(2) -sqrt(2);
       sqrt(2)  sqrt(2);
       sqrt(2) -sqrt(2)];

figure('Position', [403,395,150,150]);
Tbox = {'LE', 'LH', 'RE', 'RH', 'LE&LH', 'LE&RE', 'LH&RH', 'RE&RH'};

for i = 1:4
    Bv(i, :) = Pv(i, :) / norm(Pv(i, :));
    quiver(0, 0, Bv(i, 1), Bv(i, 2), 'Color', Cmp(i, :), 'LineWidth', 2, 'MaxHeadSize', 0.4);
    text(1.1*Bv(i, 1), 1.1*Bv(i, 2), Tbox{i}, 'Color', Cmp(i, :), 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    text(0.8*Bv(i, 1), 0.8*Bv(i, 2), Tbox{i+4}, 'Color', Cmp(i+4, :), 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
    hold on
end

axis equal
axis([-1 1 -1 1]);
axis off
