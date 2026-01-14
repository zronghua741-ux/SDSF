function envList = merge_adjacent_if_nonsig(envList0, X, minLen, alpha, energy_ratio, opts)
envList = envList0(:);
changed = true;

while changed
    changed = false;
    i = 1;

    while i < numel(envList)
        s1 = envList(i).s;   e1 = envList(i).e;
        s2 = envList(i+1).s; e2 = envList(i+1).e;

        n1 = e1 - s1 + 1;
        n2 = e2 - s2 + 1;

        % 如果两段都够长（或你也可以放宽：只要合并后够长就行）
        if n1 >= minLen && n2 >= minLen
            Xpair = X(s1:e2, :);

            % ✅ 关键：检验“当前边界 e1|s2”是否显著
            cRel = e1 - s1 + 1; % 边界在 Xpair 内的相对位置
            p = block_perm_pvalue_fixedsplit(Xpair, cRel, energy_ratio, opts);

            if p >= alpha
                envList(i).e = e2;
                envList(i+1) = [];
                changed = true;
                continue;
            end
        end

        i = i + 1;
    end
end


end
