function envList = segment_environments_sig(X, minLen, alpha, energy_ratio, opts)
% 显著性证书驱动的由粗到细分裂 + 相邻合并
% X: T x d

T = size(X,1);

% 初始：一个大段
queue = struct('s', 1, 'e', T);
queue = queue(:);

% ✅ out 必须是空 struct 数组（不能 out=[]）
out = struct('s', {}, 'e', {});

while ~isempty(queue)
    cur = queue(1);
    queue(1) = [];

    s = cur.s; e = cur.e;
    n = e - s + 1;

    % 太短就直接收下（无法保证左右都 >= minLen）
    if n < 2*minLen
        out(end+1,1) = cur; %#ok<AGROW>
        continue;
    end

    Xseg = X(s:e, :);

    % 找最大差异切点
    [~, cRel] = best_split_point(Xseg, minLen, energy_ratio, opts.maxCand);
    if isempty(cRel)
        out(end+1,1) = cur; %#ok<AGROW>
        continue;
    end

    % ✅ 切点合法性保护（避免一边太短）
    leftLen  = cRel;
    rightLen = n - cRel;
    if leftLen < minLen || rightLen < minLen
        out(end+1,1) = cur; %#ok<AGROW>
        continue;
    end

    % 块置换检验：对“最大差异”是否显著
    p = block_perm_pvalue_maxsplit(Xseg, minLen, energy_ratio, opts);

    if p < alpha
        c = s + cRel - 1;
        left  = struct('s', s,   'e', c);
        right = struct('s', c+1, 'e', e);

        % 继续分裂（左、右优先）
        queue = [left; right; queue]; %#ok<AGROW>
    else
        out(end+1,1) = cur; %#ok<AGROW>
    end
end

% 排序
[~, idx] = sort([out.s]);
out = out(idx);

% 相邻合并（纠正过分割）
envList = merge_adjacent_if_nonsig(out, X, minLen, alpha, energy_ratio, opts);
envList = envList(:);
end
