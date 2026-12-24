function [macroF1, macroACC, AbM] = cross_vaild(X, ylab, cycle, varargin)
%CROSS_VAILD Repeated random-subsplit LDA classification.
%
%   [macroF1, macroACC, AbM] = cross_vaild(X, ylab, cycle)
%
%   Repeats `cycle` times: split trials into 80% train / 20% test, z-score
%   features with training statistics, fit a regularized linear
%   discriminant (fitcdiscr, uniform priors, Gamma = 0.5), and evaluate on
%   the test split.
%
%   Inputs:
%     X     : [nTrials x nFeatures] feature matrix
%     ylab  : [nTrials x 1] class labels
%     cycle : number of random repeats
%     varargin{1} : optional Gamma regularization (default 0.5)
%
%   Outputs:
%     macroF1  : [mean std] macro-averaged F1 across repeats
%     macroACC : [mean std] macro-averaged per-class accuracy
%     AbM      : class x class average normalized confusion matrix

Gamma = 0.5;
if ~isempty(varargin)
    Gamma = varargin{1};
end

Codn = 1:size(X, 1);
condu = unique(ylab);
classm = length(condu);
AbM = zeros(cycle, classm, classm);

for h = 1:cycle
    V1 = randsample(Codn, floor(length(Codn)*0.80));
    V2 = setdiff(Codn, V1);

    meanX = mean(X(V1,:));      stdX = std(X(V1,:));
    train_X = zscore(X(V1,:), [], 1);
    model = fitcdiscr(train_X, ylab(V1), 'DiscrimType', 'linear', 'Prior', 'uniform', 'Gamma', Gamma);

    test_X = bsxfun(@rdivide,  bsxfun(@minus, X(V2, :), meanX), stdX);
    [pred, prob] = predict(model, test_X);
    C = confusionmat(ylab(V2), pred);
    [macroF1(h), macroACC(h)] = computeMacroF1AndACC(C);

    try
        AbM(h, :, :) = C ./ repmat(sum(C, 2), 1, size(C, 1));
    catch
        AbM(h, :, :) = NaN;
    end
end

AbM = squeeze(mean(AbM, "omitnan"));
macroF1 = [mean(macroF1) std(macroF1)];
macroACC = [mean(macroACC) std(macroACC)];

end
