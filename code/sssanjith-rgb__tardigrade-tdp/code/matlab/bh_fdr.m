function q = bh_fdr(p)
% bh_fdr  Benjamini-Hochberg false discovery rate q-values.
% p is a vector of raw p-values, q is the same size, adjusted.
% Computed by hand, no toolbox. The smallest p gets the strongest
% correction, and q is forced non-decreasing when read from the
% largest p downwards, so the q-values stay monotone.
n = numel(p);
[ps, order] = sort(p(:));
q_sorted = zeros(n,1);
prev = 1;
for i = n:-1:1
    q_sorted(i) = min(prev, ps(i)*n/i);
    prev = q_sorted(i);
end
q = zeros(n,1);
q(order) = q_sorted;
end
