function Ssh = shrink_cov_to_identity(Xc, S)
% Ledoit-Wolf 风格 shrink（固定公式，无需手调lambda）
% 目标：mu*I
[n, d] = size(Xc);
mu = trace(S) / d;
F = mu * eye(d);

% gamma = ||S - F||_F^2
gamma = norm(S - F, 'fro')^2 + 1e-12;

% phi = (1/n) sum ||x_i x_i' - S||_F^2
phi = 0;
for i = 1:n
    xi = Xc(i,:)';
    Si = (xi * xi');  % 未除以n（比例不影响最终 shrink 的数量级）
    phi = phi + norm(Si - S, 'fro')^2;
end
phi = phi / max(n,1);

% shrink intensity
shrink = min(max(phi / gamma / max(n,1), 0), 1);

Ssh = (1 - shrink) * S + shrink * F;
end