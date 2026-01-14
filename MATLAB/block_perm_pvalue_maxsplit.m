function p = block_perm_pvalue_maxsplit(Xseg, minLen, energy_ratio, opts)
n = size(Xseg,1);

[Dobs, ~] = best_split_point(Xseg, minLen, energy_ratio, opts.maxCand);
if isempty(Dobs)
    p = 1.0;
    return;
end

blockLen = max(8, round(sqrt(n)));
nPerm = opts.nPerm;
Dperm = zeros(nPerm,1);

% 预生成 blocks（cell of vectors）
idx = 1:n;
blocks = {};
b = 1;
while b <= n
    blocks{end+1} = idx(b:min(n, b+blockLen-1)); %#ok<AGROW>
    b = b + blockLen;
end
nb = numel(blocks);

for t = 1:nPerm
    ord = randperm(nb);
    permIdx = cell2mat(blocks(ord));   % ✅替换掉循环拼接，快很多
    Xp = Xseg(permIdx, :);

    Dperm(t) = best_split_point(Xp, minLen, energy_ratio, opts.maxCand);
end

p = (1 + sum(Dperm >= Dobs)) / (nPerm + 1);
end
