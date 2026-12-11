function C = hg_cases()
%HG_CASES  Monte Carlo case list (block, basis, level, Lc, dG, dS, kernel, les).
LC = [0 0.5 1 2 5 10 Inf];
C = struct('block', {}, 'basis', {}, 'level', {}, 'Lc', {}, 'dG', {}, 'dS', {}, 'kernel', {}, 'les', {});
add = @(C, b, ba, lv, L, dG, dS, k, les) [C, struct('block', b, 'basis', ba, 'level', lv, 'Lc', L, 'dG', dG, 'dS', dS, 'kernel', k, 'les', les)];
for les = {'CSR', 'FE'}
    for T = [10 15 20 25 30], for L = LC, C = add(C, 'base', 'age', T, L, 0.3, 0.4, 'exp', les{1}); end, end
    for f = [0.1 0.2 0.3 0.5], for L = LC, C = add(C, 'base', 'A', f, L, 0.3, 0.4, 'exp', les{1}); end, end
end
for T = [15 25], for L = LC, C = add(C, 'pureSpatial', 'age', T, L, 0.0, 0.5, 'exp', 'CSR'); end, end
for p = [0.1 0.2 0.3], for L = LC, C = add(C, 'base', 'B', p, L, 0.3, 0.4, 'exp', 'CSR'); end, end
for dS = [0.2 0.6], for L = [0 1 2 5 Inf], C = add(C, sprintf('dS%.1f', dS), 'age', 25, L, 0.3, dS, 'exp', 'CSR'); end, end
for L = [0.5 1 2 5 10], C = add(C, 'sqexp', 'age', 25, L, 0.3, 0.4, 'sqexp', 'CSR'); end
end
