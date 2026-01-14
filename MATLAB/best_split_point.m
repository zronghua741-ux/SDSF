function [Dmax, cRel_best] = best_split_point(Xseg, minLen, energy_ratio, maxCand)
n = size(Xseg,1);
if n < 2*minLen
    Dmax = []; cRel_best = [];
    return;
end

cand = (minLen):(n-minLen);
if isempty(cand)
    Dmax = []; cRel_best = [];
    return;
end

if numel(cand) > maxCand
    ii = unique(round(linspace(1, numel(cand), maxCand)));
    cand = cand(ii);
end

Dbest = -inf;
cRel_best = cand(1);

for k = 1:numel(cand)
    c = cand(k);
    XL = Xseg(1:c, :);
    XR = Xseg(c+1:end, :);

    PL = proj_matrix_from_segment(XL, energy_ratio);
    PR = proj_matrix_from_segment(XR, energy_ratio);

    D = norm(PL - PR, 'fro');

    if D > Dbest
        Dbest = D;
        cRel_best = c;
    end
end

Dmax = Dbest;
end
