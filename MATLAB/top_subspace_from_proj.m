function [U, r] = top_subspace_from_proj(Pbar, energy_ratio)
% 从 Pbar 再抽一次公共子空间
Pbar = (Pbar + Pbar')/2;
[V, D] = eig(Pbar);
[evals, idx] = sort(diag(D), 'descend');
V = V(:, idx);
evals = max(evals, 0);

totE = sum(evals);

% ✅ Pbar 近零时不要硬给 r=1，直接 r=0 触发回退
if totE < 1e-12
    r = 0;
    U = zeros(size(Pbar,1), 0);
    return;
end

cumE = cumsum(evals);
r = find(cumE / (totE + 1e-12) >= energy_ratio, 1, 'first');
if isempty(r), r = 1; end

U = V(:, 1:r);
end
