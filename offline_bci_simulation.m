%% Offline simulation of 8D center-out BCI control
%
% Full offline pipeline:
%   1. Cross-validated decoding of PSD patterns into three class schemas
%      (single+dual 8-class, single 4-class, merged single+dual 4-class).
%   2. A center-out task simulation in which a population-vector cursor is
%      driven by stochastic movement selection, corrupted by the measured
%      confusion matrix of the decoder.
%
% The script is self-contained: the confusion matrices are computed here
% from data/PSDdata-<SUBJECT>.mat (in the internal project they were
% cached to confusion_*.mat files).
%
% Input : data/PSDdata-<SUBJECT>.mat  (Spectra, Ylab, fb)
% Output: console accuracies + histogram of simulated hit times
%
% NOTE: the permutation sweep (5040 re-orderings of the 8 population
% vectors) takes several minutes to compute.
%
% Requires: Statistics and Machine Learning Toolbox (fitcdiscr, normrnd)

clearvars -except SUBJECT
clc

% Participant: set before running to override the default, e.g.
%   SUBJECT = 'P02';  offline_bci_simulation
if ~exist('SUBJECT', 'var'), SUBJECT = 'P01'; end   % 'P01' | 'P02'

load(fullfile('data', ['PSDdata-' SUBJECT '.mat']));   % -> Spectra, Ylab, fb

% Trial indices to discard (flagged bad trials in the original analysis)
if strcmp(SUBJECT, 'P01')
    indx = [];
else
    indx = [29 164 627 857 858 1025 1026 1527 1528];
end


%% 1. Cross-validated decoding -------------------------------------------
% (a) single + dual, 8 classes (Rest + 4 single + 4 dual)
ylab = Ylab;
X = permute(log10(Spectra), [3 1 2]);   X = X(:, :);
X(indx, :) = []; ylab(indx) = [];

condu = [100 101 102 103 104 121 122 125 126];
X = X(ismember(ylab, condu), :);
ylab = ylab(ismember(ylab, condu));
[macroF1, macroACC, C_sd8D] = cross_vaild(X, ylab, 100);
disp(macroACC)

% (b) single movements only (Rest + 4 classes)
ylab = Ylab;
X = permute(log10(Spectra), [3 1 2]);   X = X(:, :);
X(indx, :) = []; ylab(indx) = [];

condu = [100 101 102 103 104];
X = X(ismember(ylab, condu), :);
ylab = ylab(ismember(ylab, condu));
[macroF1, macroACC, C_sg4D] = cross_vaild(X, ylab, 100);
disp(macroACC)

% (c) single + dual movements merged into 4 movement groups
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


%% 2. Center-out simulation ----------------------------------------------
% Optimal population vectors (from the original analysis)
if strcmp(SUBJECT, 'P01')
    Pv_best = [0         0;
              -0.9690    1.7496;
              -0.9148   -1.7784;
               1.9286    0.5294;
               1.7134   -1.0316;
              -1.9754   -0.3128;
              -0.6616    1.8874;
              -0.2890   -1.9790;
               1.9786   -0.2916];
else
    Pv_best = [0         0;
              -1.5959    1.2054;
              -1.4437   -1.3840;
               1.1776    1.6166;
               1.2855   -1.5322;
              -1.8944   -0.6412;
               0.9028    1.7847;
              -0.2019   -1.9898;
               1.9892    0.2078];
end

% Uniform 8-direction population vectors (8D schema; row 1 = rest)
Pv = [0         0;
    -sqrt(2)  sqrt(2);
    -sqrt(2)  -sqrt(2);
     sqrt(2)   sqrt(2);
     sqrt(2)  -sqrt(2);
    -2      0;
     0       2;
     0      -2;
     2       0];

% 4D schema (single movements only)
sPv = Pv(1:5, :);


%% Permutation sweep: re-order the 8 direction vectors
rng('default');                  % reproducibility (not in the original run)
Comb = perms(3:9);
TTim = zeros(1, size(Comb, 1));
for j = 1:size(Comb, 1)
    rPV = Pv;
    rPV(3:9, :) = Pv(Comb(j, :), :);
    [tt, ~] = co_sim(rPV, C_sd8D, 9);
    TTim(j) = mean(tt(:));
    if mod(j, 200) == 0
        j
    end
end

% Optimal / baseline schemas
[tt, ~] = co_sim(Pv_best, C_sd8D, 9);    % single & dual, 8D
TTim = [TTim mean(tt(:))];

[tt, ~] = co_sim(sPv, C_sg4D, 9);        % single movement, 4D
TTim = [TTim mean(tt(:))];

[tt, ~] = co_sim(sPv, C_sd4D, 9);        % single & dual merged, 4D
TTim = [TTim mean(tt(:))] ;


%% Hit-time distribution
figure('Position', [573,577,285.3,179.9])
histogram(TTim, 20, 'EdgeColor', 'none', 'FaceColor', [0.75 0.75 0.75], 'Normalization', 'probability');
xline(TTim(end-2), '--', 'Color', [0.8500 0.3250 0.098], 'LineWidth', 1);
text(TTim(end-2)+0.15, 0.14, 'Sing. & Dual. 8D', 'Color', [0.8500 0.3250 0.098], 'FontName', 'Arial', 'Rotation', 270);

xline(TTim(end), ':', 'Color', [0.65 0.65 0.65], 'LineWidth', 1);
text(TTim(end)+0.15, 0.14, 'Sing. & Dual. 4D', 'Color', [0.65 0.65 0.65], 'FontName', 'Arial', 'Rotation', 270);

xline(TTim(end-1), '-.', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
text(TTim(end-1)+0.15, 0.14, 'Sing. Move. 4D', 'Color', [0.5, 0.5, 0.5], 'FontName', 'Arial', 'Rotation', 270);

xlabel('Hit time (s)', 'FontName', 'Arial');
yticks([0 0.07 0.14]);
if strcmp(SUBJECT, 'P01')
    axis([4 10 0 0.14]);
else
    axis([2 8 0 0.14]);
end
box off


%% Local functions ---------------------------------------------------------

function [TT, LoGer] = co_sim(Pv, M, times)
% Simulate center-out reaching. The cursor moves in the direction of a
% randomly drawn movement vector; the movement is drawn from a prior that
% favors vectors pointing at the target, then filtered through the decoder
% confusion matrix M.

TT = zeros(8, times);

for tar = 1:8
    Tarpos = 0.4*[cos((tar-1)*pi/4) sin((tar-1)*pi/4)];
    for j = 1:times
        Loger.X = [0 0];
        Loger.T = 0;
        while (norm(Loger.X(end, :) - Tarpos) >= 0.11) && (Loger.T < 10)
            P_tar = Tarpos - Loger.X(end, :);       % target-directed vector
            m_porb = gen_move_prob(P_tar, Pv, 0.1); % movement prior
            m_porb = gen_post_porb(m_porb, M);      % decoder posterior
            V1 = m_porb * Pv;
            V2 = nfunc(P_tar, m_porb) .* V1;
            Loger.X = [Loger.X; Loger.X(end, :) + 0.025 * V2];
            Loger.T = Loger.T + 0.2;
        end
        LoGer(tar, j) = Loger;
        TT(tar, j) = Loger.T;
    end
end

end


function prob = gen_move_prob(P_tar, PV, prest)
% Prior probability of each movement vector given the target direction.

theta = zeros(1, size(PV, 1));
prob = zeros(1, size(PV, 1));
for i = 2:size(PV, 1)
    in_pord = (PV(i, :)*P_tar') / (norm(PV(i, :)) * norm(P_tar));
    in_pord = min(in_pord, 1);
    in_pord = max(in_pord, -1);
    theta(i) = acos(in_pord);
end

theta(1) = pi;
[s_theta, ind] = sort(theta);

dphi = angle(PV(ind(1), 1)+1j*PV(ind(1), 2)) - angle(PV(ind(2), 1)+1j*PV(ind(2), 2));
dphi = abs(angle(exp(1j*dphi)));

prob(ind(1)) = s_theta(2) / dphi;
prob(ind(2)) = s_theta(1) / dphi;
prob(1) = prest;                 % rest has a fixed small prior
prob = prob ./ sum(prob);
end


function prob = gen_post_porb(m_porb, M)
% Draw one movement from the prior, then map it to the decoder posterior
% through the confusion matrix M. (Equivalent to the original randsrc
% call, but without requiring the Communications Toolbox.)
cdf = cumsum(m_porb(:)');
ind = find(cdf >= rand, 1, 'first');
V = 0 * m_porb;
V(ind) = 1;
prob = V * M;
end


function u = nfunc(P_tar, m_porb)
% Speed modulation by target distance and rest probability.
x = 5*norm(P_tar) - 1;
x = x + normrnd(0, 0.4, 1);
u = 0.2*tanh(x) + 0.8;
u = (1-m_porb(1).^0.25) .* u;
end
