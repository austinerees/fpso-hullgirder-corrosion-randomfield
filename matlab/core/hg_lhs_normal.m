function Z = hg_lhs_normal(n, k, rs)
%HG_LHS_NORMAL  n x k Latin-hypercube sample of independent standard normals (stream rs).
U = zeros(n, k);
for j = 1:k
    U(:, j) = (randperm_rs(rs, n)' - rand_rs(rs, n, 1)) / n;
end
Z = hg_norminv(min(max(U, 1e-12), 1 - 1e-12));
end
function p = randperm_rs(rs, n), [~, p] = sort(rand_rs(rs, 1, n)); end
function u = rand_rs(rs, a, b)
if isempty(rs), u = rand(a, b); else, u = rand(rs, a, b); end
end
