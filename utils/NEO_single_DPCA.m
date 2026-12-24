function [W, V, explVar] = NEO_single_DPCA(Xfull, ylab, condu)
% Single-factor demixed PCA (movement-marginalized PCA, see Methods Eq. 2-4)
% Xfull: [nFeatures x nSamples] standardized feature matrix
% ylab:  [nSamples x 1] class labels
% condu: vector of class labels to marginalize over, e.g. unique(ylab)

% Task-marginalized mean patterns (tile condition means within each class)
Xmargs = Xfull;
for i = 1:length(condu)
    Xmargs(:, ylab==condu(i)) = repmat(mean(Xfull(:, ylab==condu(i)), 2), 1, floor(sum(ylab==condu(i))));
end

C = Xmargs*Xfull'/(Xfull*Xfull') ; % OLS matrix A_OLS (Methods Eq. 4)
M = C*Xfull;
[U, ~, ~] = eigs(M*M', length(condu));
encoder = U;
decoder = U'*C;

% transposing
V = encoder;
W = decoder';

% flip encoder signs so that each encoder has mostly positive entries
toFlip = find(sum(sign(V))<0);
W(:, toFlip) = -W(:, toFlip);
V(:, toFlip) = -V(:, toFlip);


% center features for variance accounting
X = bsxfun(@minus, Xfull, mean(Xfull,2));
explVar.totalVar = sum(sum(X.^2));

% total marginalized variance
XmargsC = bsxfun(@minus, Xmargs, mean(Xfull,2));
explVar.totalMarginalizedVar = sum(XmargsC(:).^2);

% PCA explained variance
[~,S,~] = svd(X', 'econ');
S = diag(S);
S = S(1:size(W,2));
explVar.cumulativePCA = cumsum(S.^2'/ explVar.totalVar * 100);

% dPCA explained variance
Z = V'*X;
for i=1:size(W, 2)
    explVar.cumulativeDPCA(i) = 100 - sum(sum((X - V(:,1:i)*Z(1:i,:)).^2)) / explVar.totalVar * 100;
    % Variance explained by each encoder axis (component variance)
    explVar.componentVar(i) = sum(Z(i,:).^2) / explVar.totalVar * 100;
    Zm = V(:,i)'*XmargsC;
    explVar.margVar(i) = sum(Zm.^2) / explVar.totalVar * 100;
end


end