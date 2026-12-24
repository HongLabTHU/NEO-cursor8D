%% Class separability of single/dual movement PSD patterns
%
% Computes the pairwise Mahalanobis distance between the eight movement
% classes (4 single + 4 dual) in high-gamma PSD space, and clusters the
% classes with Ward linkage.
%
% Input : data/PSDdata-<SUBJECT>.mat  (Spectra, Ylab, fb)
% Output: class-distance matrix (imagesc) + dendrogram
%
% Requires: Statistics and Machine Learning Toolbox (prctile, linkage,
%           dendrogram, optimalleaforder)

clearvars -except SUBJECT
clc

% Participant: set before running to override the default, e.g.
%   SUBJECT = 'P02';  class_distance_clustering
if ~exist('SUBJECT', 'var'), SUBJECT = 'P01'; end   % 'P01' | 'P02'

load(fullfile('data', ['PSDdata-' SUBJECT '.mat']));   % -> Spectra, Ylab, fb

Preprocess_funy = @(Ylab) Ylab;
Preprocess_funx = @(Spectra) bsxfun(@minus, sqrt(Spectra), ...
    mean(sqrt(Spectra(:, :, Ylab == 100)), 3));   % RMS minus rest baseline

ylab = Preprocess_funy(Ylab);
X = permute(Preprocess_funx(Spectra(fb > 50, :, :)), [3 1 2]);
X = X(:, :);                     % trials x (freq x channels)

% Remove outlier trials (98th percentile of max |PSD|)
indx = max(abs(X)') > prctile(max(abs(X)'), 98);
X(indx, :) = []; ylab(indx) = [];

condu = [101 102 103 104 121 122 125 126];
Tbox = {'LE', 'LH', 'RE', 'RH', 'LE&LH', 'LE&RE', 'LH&RH', 'RE&RH'};
X = X(ismember(ylab, condu), :);
ylab = ylab(ismember(ylab, condu));

% Pairwise class Mahalanobis distances
D = compute_class_mahalanobis(X, ylab);


%% Class-distance matrix
figure('Position', [573,219,400,400]);
cmap = slanCM_palette('blues');

if strcmp(SUBJECT, 'P01')
    raks = [7 2 5 1 6 3 4 8];    % display order (P01)
    imagesc(D(raks, raks), [0 3]);
else
    raks = [1 5 2 7 4 8 3 6];    % display order (P02)
    imagesc(D(raks, raks), [2 3.5]);
end

colormap(cmap);
axis equal
xticklabels(Tbox(raks));
yticklabels(Tbox(raks));


%% Hierarchical clustering of the classes
Z = linkage(D(1:8, 1:8), 'ward');

% Branch-coloring threshold and display range used in the manuscript
% (tuned per subject: they color the three low-level clusters)
if strcmp(SUBJECT, 'P01')
    ct = 3.4;
    figure('Position', [581,495.6,286,187.3]);
    Z = dendrogram(Z, 'ColorThreshold', ct, 'Reorder', optimalleaforder(Z, D(1:8, 1:8)));
    set(Z, 'LineWidth', 1.2);
    ylabel('Cluster Distance', 'FontSize', 11);
    xticks(1:8);
    xticklabels(Tbox(str2num(xticklabels)'));
    ylim([1.5 6]); yticks([1.5 6]);
else
    ct = 4.5;
    figure('Position', [581,495.6,286,187.3]);
    Z = dendrogram(Z, 'ColorThreshold', ct, 'Reorder', optimalleaforder(Z, D(1:8, 1:8)));
    set(Z, 'LineWidth', 1.2);
    ylabel('Cluster Distance', 'FontSize', 11);
    xticks(1:8);
    xticklabels(Tbox(str2num(xticklabels)'));
    ylim([3.2 5.4]); yticks([3.2 5.4]);
end


%% Local functions
function [MD_matrix, class_means, class_cov_inv] = compute_class_mahalanobis(X, Ylab)
    % Pairwise Mahalanobis distances between classes.
    %   X    : [nSamples x nFeatures]
    %   Ylab : [nSamples x 1] class labels

    unique_classes = unique(Ylab);
    N = length(unique_classes);

    if size(X, 1) <= size(X, 2)
        warning('Samples <= features: covariance estimate may be ill-conditioned.');
    end

    % Pooled covariance estimate
    global_cov = cov(X);
    if rank(global_cov) < size(global_cov, 1)
        lambda = 1e-6;
        global_cov = global_cov + lambda * eye(size(global_cov));
        warning('Covariance nearly singular; ridge regularization added.');
    end
    global_cov_inv = inv(global_cov);

    % Class means
    class_means = zeros(N, size(X, 2));
    for i = 1:N
        class_idx = (Ylab == unique_classes(i));
        class_means(i, :) = mean(X(class_idx, :), 1);
    end

    % Pairwise distances
    MD_matrix = zeros(N, N);
    for i = 1:N
        for j = 1:N
            diff = class_means(i, :) - class_means(j, :);
            MD_matrix(i, j) = sqrt(diff * global_cov_inv * diff');
        end
    end
    MD_matrix = (MD_matrix + MD_matrix') / 2;   % symmetrize

    % Optional per-class covariance inverses
    if nargout > 2
        class_cov_inv = cell(N, 1);
        for i = 1:N
            class_idx = (Ylab == unique_classes(i));
            class_data = X(class_idx, :);
            if sum(class_idx) > 1
                class_cov = cov(class_data);
                if rank(class_cov) < size(class_cov, 1)
                    lambda = 1e-6;
                    class_cov = class_cov + lambda * eye(size(class_cov));
                end
                class_cov_inv{i} = inv(class_cov);
            else
                warning('Class %d has a single sample; covariance skipped.', unique_classes(i));
                class_cov_inv{i} = [];
            end
        end
    end
end
