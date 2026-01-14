tic;
clc; clear; close all;

%% ===================== 0) 读数据 =====================
file = 'C:\Users\dell\Desktop\张容华硕士论文第二篇-元月前\数据集\all_six_datasets\all_six_datasets\illness\national_illness.csv';
tbl = readtable(file);
Y_raw = table2array(tbl(:, 2:end));   % T x d
[T, d] = size(Y_raw);

% X = data;
% feat = 1;
% 
% Y_raw = squeeze(X(:,:,feat));   % -> 17856 x 170 (二维)
% [T, d] = size(Y_raw);

%% ===================== 1) 训练/测试划分 =====================
trainRatio = 0.9;
T_train = floor(T * trainRatio);

Y_train_raw = Y_raw(1:T_train, :);
Y_test_raw  = Y_raw(T_train+1:end, :);

%% ===================== 2) 标准化（训练统计量）=====================
mu = mean(Y_train_raw, 1);
sigma = std(Y_train_raw, 0, 1);
sigma(sigma == 0) = 1;

Y_train = (Y_train_raw - mu) ./ sigma;   % 给 Python 训练用（已标准化）

%% ===================== 3) 分段用的结构视图（可选 total）=====================
use_total_for_structure = true;

X_seg = Y_train;
if use_total_for_structure
    X_seg2 = zeros(size(Y_train));
    for j = 1:d
        X_seg2(:, j) = total(Y_train(:, j));
    end
    X_seg = X_seg2;
end

%% ===================== 4) 稳定环境：显著性证书驱动的由粗到细 =====================
seq_len  = 96;
pred_len = 96;

alpha = 0.05;
energy_ratio = 0.90;

minLen = max(2*seq_len, 4*pred_len);
 
opts = struct();
opts.maxCand = 25;
opts.nPerm   = 200;
opts.blockLenMode = "sqrt";

envList = segment_environments_sig(X_seg, minLen, alpha, energy_ratio, opts);
M = numel(envList);
fprintf('[SV] env count = %d\n', M);
for m = 1:M
    s = envList(m).s; e = envList(m).e;
    fprintf('  env %d: [%d, %d], len=%d\n', m, s, e, e-s+1);
end

%% ===================== 5) 环境投影 {P_m} + 长度加权平均投影 得 Pbar =====================
Psum_w = zeros(d,d);
Wsum   = 0;

P_list = cell(max(M,1), 1);
L_list = zeros(max(M,1), 1);

if M >= 1
    for m = 1:M
        s = envList(m).s;
        e = envList(m).e;

        Xm_raw = Y_train(s:e, :);  % 用 raw(标准化) 域做子空间学习
        [Pm, ~, ~] = proj_matrix_from_segment(Xm_raw, energy_ratio);

        P_list{m} = Pm;

        Lm = e - s + 1;
        L_list(m) = Lm;

        Psum_w = Psum_w + Lm * Pm;
        Wsum   = Wsum + Lm;
    end
    Pbar = Psum_w / max(Wsum, 1);
else
    Pbar = zeros(d,d);
end

[Ustar, rstar] = top_subspace_from_proj(Pbar, energy_ratio);
P = Ustar * Ustar';
fprintf('[SV] stable r* = %d\n', rstar);

%% ===================== 6) 计算 C_GB + D_FIG + beta（✅ 支持 M==1） =====================
use_fig = true;

C_GB = 0; D_FIG = 0; beta = 0;
G_list = [];
sim_list = [];
sim_parts = [0 0 0];

eps0 = 1e-8;

if M < 1
    fprintf('[SV] env is empty (M=%d). Set C_GB=D_FIG=beta=0.\n', M);

elseif M == 1
    % ✅ 关键：M==1 视作“全局稳定环境”
    % C_GB 没法做跨环境差异 -> 直接置 1
    C_GB = 1;

    if use_fig
        % 仍然可以计算 FIG（全局一段）
        [D_FIG, G_list, sim_list, sim_parts] = compute_fig_drift_env_fuzzy(Y_train, envList, P);
        D_FIG = min(max(D_FIG, 0), 1);

        if isempty(sim_list) || ~isnumeric(sim_list), sim_list = []; end
        if isempty(sim_parts) || ~isnumeric(sim_parts) || numel(sim_parts) < 3
            sim_parts = [0 0 0];
        else
            sim_parts = sim_parts(:).';
            sim_parts = sim_parts(1:3);
        end
    else
        D_FIG = 0;
    end

    beta = C_GB * (1 - D_FIG);
    beta = min(max(beta, 0), 1);

    fprintf('[SV] M==1 -> treat as GLOBAL STABLE | C_GB=%.4f, D_FIG=%.4f, beta=%.4f\n', C_GB, D_FIG, beta);

else
    normP = norm(P, 'fro') + eps0;

    diffs = zeros(M,1);
    for m = 1:M
        diffs(m) = norm(P_list{m} - P, 'fro') / normP;
    end
    w = L_list(1:M);
    w = w / max(sum(w), eps0);

    C_GB = 1 - sum(w .* diffs);
    C_GB = min(max(C_GB, 0), 1);

    if use_fig
        [D_FIG, G_list, sim_list, sim_parts] = compute_fig_drift_env_fuzzy(Y_train, envList, P);
        D_FIG = min(max(D_FIG, 0), 1);

        if isempty(sim_list) || ~isnumeric(sim_list), sim_list = []; end
        if isempty(sim_parts) || ~isnumeric(sim_parts) || numel(sim_parts) < 3
            sim_parts = [0 0 0];
        else
            sim_parts = sim_parts(:).';
            sim_parts = sim_parts(1:3);
        end
    else
        D_FIG = 0;
        G_list = [];
        sim_list = [];
        sim_parts = [0 0 0];
    end

    beta = C_GB * (1 - D_FIG);
    beta = min(max(beta, 0), 1);

    fprintf('[SV] (use_fig=%d) C_GB=%.4f, D_FIG=%.4f, beta=%.4f\n', use_fig, C_GB, D_FIG, beta);
end

%% ===================== 7) 路由信号：CI / SV_BASE / SV_HYBRID（✅ 去掉 M<2 强制CI） =====================
% ✅ 只要 M>=1、rstar>=1、P/beta 有效，就允许路由
sv_ready_flag = 1;
if M < 1 || rstar < 1 || any(~isfinite(P(:))) || any(~isfinite(Ustar(:))) || ~isfinite(beta)
    sv_ready_flag = 0;
end

beta_min = 0.05;
beta_cd  = 0.40;

fallback_flag = 0;
I = eye(d);

if sv_ready_flag == 0
    route_mode = "CI";
    fallback_flag = 1;
    P_beta = I;
    fprintf('[ROUTE] sv_ready_flag=0 -> FORCE CI | M=%d, r*=%d\n', M, rstar);
else
    if beta < beta_min
        route_mode = "CI";
        fallback_flag = 1;
        P_beta = I;
        fprintf('[ROUTE] beta < beta_min -> CI | beta=%.4f < %.4f\n', beta, beta_min);
    else
        P_beta = (1 - beta) * I + beta * P;
        if beta >= beta_cd
            route_mode = "SV_HYBRID";
            fprintf('[ROUTE] beta >= beta_cd -> SV_HYBRID | beta=%.4f >= %.4f\n', beta, beta_cd);
        else
            route_mode = "SV_BASE";
            fprintf('[ROUTE] beta in [beta_min, beta_cd) -> SV_BASE | beta=%.4f\n', beta);
        end
    end
end

fprintf('[ROUTE-SUMMARY] route_mode=%s | fallback_flag=%d | sv_ready_flag=%d | beta=%.4f | beta_min=%.4f | beta_cd=%.4f | M=%d | r*=%d\n', ...
    route_mode, fallback_flag, sv_ready_flag, beta, beta_min, beta_cd, M, rstar);

%% ===================== 8) 保存给 Python runner（TS_SV 模式）=====================
outMat = 'ETTh1_input.mat';

save(outMat, ...
    'Y_train','Y_test_raw','mu','sigma', ...
    'envList','P_list','L_list','P','Ustar','rstar', ...
    'C_GB','D_FIG','beta','P_beta','beta_min','beta_cd','fallback_flag', ...
    'route_mode','sv_ready_flag', ...
    'G_list','sim_list','sim_parts', ...
    'trainRatio','seq_len','pred_len','alpha','energy_ratio','minLen','opts', ...
    'use_total_for_structure','use_fig');

fprintf('[SV] Saved: %s\n', outMat);
toc;

fprintf('[SV] rstar=%d (0 means no reliable stable subspace)\n', rstar);
if ~isempty(sim_list)
    fprintf('[FIG] sim_list (avg) = %.4f\n', mean(sim_list(:)));
else
    fprintf('[FIG] sim_list (avg) = NaN (empty)\n');
end
fprintf('[FIG] sim_parts [tp curv resE] = [%.4f %.4f %.4f]\n', sim_parts(1), sim_parts(2), sim_parts(3));
