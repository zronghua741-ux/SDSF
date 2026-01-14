function [P, U, r] = proj_matrix_from_segment(Xseg, energy_ratio)
% Xseg: n x d
[n, d] = size(Xseg);

Xc = Xseg - mean(Xseg,1);

% ✅ 用 n-1 更常见（避免能量偏小）
S = (Xc' * Xc) / max(n-1, 1);

% 简单稳健：收缩到单位阵（如果你已有 shrink_cov_to_identity 就继续用）
S = shrink_cov_to_identity(Xc, S);

S = (S + S')/2;
[V, D] = eig(S);
[evals, idx] = sort(diag(D), 'descend');
V = V(:, idx);
evals = max(evals, 0);

totE = sum(evals);

% ✅ 如果几乎没能量（常数段/全零），直接返回空子空间（r=0）
if totE < 1e-12
    r = 0;
    U = zeros(d,0);
    P = zeros(d,d);
    return;
end

cumE = cumsum(evals);
r = find(cumE / (totE + 1e-12) >= energy_ratio, 1, 'first');
if isempty(r), r = 1; end

U = V(:, 1:r);
P = U * U';
end
