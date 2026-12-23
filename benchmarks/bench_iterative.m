function fig = bench_iterative
%BENCH_ITERATIVE Poisson equation on a 15 x 15 grid with iterative methods.
    m = 15; e = ones(m, 1); K = spdiags([-e 2*e -e], -1:1, m, m); I = speye(m);
    A = kron(I, K) + kron(K, I); b = ones(m^2, 1); x0 = zeros(m^2, 1);
    best = 2/(1 + sin(pi/(m + 1)));        % optimal omega for this problem
    [~, a] = jacobi(A, b, x0, 1e-10); [~, g] = gauss_seidel(A, b, x0, 1e-10);
    [~, s] = sor(A, b, best, x0, 1e-10);
    w = [1:0.05:1.6, 1.62:0.02:1.96]; count = zeros(size(w));
    for i = 1:numel(w), [~, q] = sor(A, b, w(i), x0, 1e-10); count(i) = q.iterations; end
    [fig, ax] = new_figure(["Poisson equation, 225 unknowns", "Effect of omega in SOR"], ...
        ["Iteration", "\omega"], ["Relative residual", "Iterations to reach 10^{-10}"]);
    add_series(ax(1), 1:a.iterations, a.residuals, "Jacobi", 1);
    add_series(ax(1), 1:g.iterations, g.residuals, "Gauss-Seidel", 2);
    add_series(ax(1), 1:s.iterations, s.residuals, sprintf("SOR, omega = %.2f", best), 3);
    set(ax(1), 'YScale', 'log'); legend(ax(1), 'Location', 'northeast', 'Box', 'off');
    add_series(ax(2), w, count, "SOR", 3);
    xline(ax(2), best, '--', sprintf('theoretical optimum %.2f', best), 'Color', [0.4 0.4 0.4], ...
        'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
    ylim(ax(2), [0 max(count)*1.05]);
end
