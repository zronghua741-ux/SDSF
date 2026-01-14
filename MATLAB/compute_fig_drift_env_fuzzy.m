function [D_FIG, G_list, sim_list, sim_parts] = compute_fig_drift_env_fuzzy(X, envList, P)

% 环境级 FIG（模糊信息粒）漂移风险 D_FIG
% 输入:
%   X       : T x d (建议用 X_struct)
%   envList : envList(m).s, envList(m).e
%   P       : d x d 稳定投影 P=U*U*'
% 输出:
%   D_FIG   : [0,1] 越大 -> 形态漂移风险越强
%   G_list  : 每个环境的粒（用于解释）
%   sim_list: 相邻环境相似度（用于排查）
% ====== 强制默认输出（关键修复）======
D_FIG = 0;
G_list = [];
sim_list = [];
sim_parts = [0 0 0];
% ====================================

M = numel(envList);
[T, d] = size(X);

if M < 2 || T < 5
    D_FIG = 0;
    G_list = [];
    sim_list = [];
    return;
end

eps0 = 1e-12;
I = eye(d);
q = [0.25 0.50 0.75];

% 每个环境的粒
G_list = repmat(struct('tp',[0 0 0],'curv',[0 0 0],'resE',[0 0 0], ...
                       's',0,'e',0,'len',0), M, 1);

for m = 1:M
    s = envList(m).s;
    e = envList(m).e;
    Xm = X(s:e, :);
    Lm = size(Xm,1);

    G_list(m).s = s;
    G_list(m).e = e;
    G_list(m).len = Lm;

    if Lm < 5
        % 太短就保持默认粒
        continue;
    end

    % --- 1) tp / curv：每通道一个值，把通道当样本 ---
    tp_ch   = zeros(d,1);
    curv_ch = zeros(d,1);

    for j = 1:d
        x  = Xm(:,j);
        dx = diff(x);
        sgn = sign(dx);
        sgn(sgn==0) = 1;

        % 转折密度：符号翻转次数比例
        tp_ch(j) = sum(sgn(1:end-1).*sgn(2:end) < 0) / max(Lm-2,1);

        % 曲率强度：二阶差分幅值 / 一阶差分幅值
        ddx = diff(dx);
        curv_ch(j) = mean(abs(ddx)) / (mean(abs(dx)) + eps0);
    end

    G_list(m).tp   = quantile(tp_ch,   q);
    G_list(m).curv = quantile(curv_ch, q);

    % --- 2) resE：稳定子空间解释不了的残差能量占比 ---
    Rm = Xm * (I - P);          % Tm x d
    Ex = mean(Xm.^2, 1) + eps0; % 1 x d
    Er = mean(Rm.^2, 1);        % 1 x d
    resE_ch = (Er ./ Ex)';      % d x 1

    G_list(m).resE = quantile(resE_ch, q);
end

% --- 3) 相邻环境粒相似度：overlap/union（支持区间 [q25,q75]）---
% --- 3) 相邻环境粒相似度：overlap/union（支持区间 [q25,q75]）---
sim_list  = zeros(M-1, 1);
sim_parts = zeros(M-1, 3);   % ✅ [sim_tp, sim_curv, sim_resE]
w_list    = zeros(M-1, 1);

for m = 2:M
    A = G_list(m-1);
    B = G_list(m);

   sim_tp   = granule_soft_sim(A.tp,   B.tp,   eps0);   
sim_curv = granule_soft_sim(A.curv, B.curv, eps0);    
sim_resE = granule_overlap_sim(A.resE, B.resE, eps0); 


    sim_parts(m-1,:) = [sim_tp, sim_curv, sim_resE];   % ✅ 保存三项
    sim_list(m-1)    = mean(sim_parts(m-1,:));         % 原来的平均仍保留

    % 长度加权（更稳）
    w_list(m-1) = min(A.len, B.len);
end


w_sum = sum(w_list);
if w_sum < eps0
    D_FIG = 0;
else
    sim_avg = sum(w_list .* sim_list) / w_sum;
    D_FIG = 1 - sim_avg;
end

D_FIG = min(max(D_FIG, 0), 1);
end