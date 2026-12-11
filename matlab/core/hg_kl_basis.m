function [Bm, K, en] = hg_kl_basis(y, z, Lc, kernel, energy)
%HG_KL_BASIS  Discrete Karhunen-Loeve basis of the element correlation matrix (distances in m).
%  Returns Bm (N x K) = Phi_K sqrt(Lambda_K), rows rescaled to unit variance; K modes for >= energy.
if nargin < 4, kernel = 'exp'; end
if nargin < 5, energy = 0.95; end
P = [y(:) z(:)] / 1000; N = size(P,1);
r = sqrt((P(:,1) - P(:,1)').^2 + (P(:,2) - P(:,2)').^2);
if strcmp(kernel, 'exp'), C = exp(-r / Lc); else, C = exp(-(r / Lc).^2); end
C = (C + C') / 2;
[V, L] = eig(C); lam = max(diag(L), 0); [lam, o] = sort(lam, 'descend'); V = V(:, o);
fr = cumsum(lam) / sum(lam); K = find(fr >= energy, 1); en = fr(K);
Bm = V(:, 1:K) .* sqrt(lam(1:K))';
Bm = Bm ./ sqrt(sum(Bm.^2, 2));
end
