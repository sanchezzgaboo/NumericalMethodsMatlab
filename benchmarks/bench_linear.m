function fig = bench_linear
%BENCH_LINEAR Time of the direct methods and effect of a small pivot.
    N = [25 50 100 200 400]; T = zeros(numel(N), 4); rng(1);
    for i = 1:numel(N)
        n = N(i); B = randn(n); A = B*B' + n*eye(n); b = randn(n, 1);
        T(i, :) = [best(@() gauss_elimination(A, b)), best(@() lu_solve(A, b)), ...
                   best(@() cholesky_solve(A, b)), best(@() A\b)];
    end
    names = ["Gauss, partial pivoting", "LU", "Cholesky", "MATLAB backslash"];
    [fig, ax] = new_figure(["Time to solve a dense system", "Error with a small pivot"], ...
        ["Unknowns n", "Pivot size \epsilon"], ["Time (s)", "Relative error"]);
    for i = 1:4, add_series(ax(1), N, T(:, i), names(i), i); end
    set(ax(1), 'XScale', 'log', 'YScale', 'log', 'XTick', N, 'XLim', [22 450]);
    legend(ax(1), 'Location', 'northwest', 'Box', 'off');
    e = 10.^(-(1:16)); E = zeros(numel(e), 2);
    for i = 1:numel(e)
        A = [e(i) 1; 1 1]; x = [1; 2]; b = A*x;
        E(i, 1) = norm(gauss_elimination(A, b, "none") - x)/norm(x);
        E(i, 2) = norm(gauss_elimination(A, b, "partial") - x)/norm(x);
    end
    E = max(E, 1e-17);
    add_series(ax(2), e, E(:, 1), "Without pivoting", 2);
    add_series(ax(2), e, E(:, 2), "Partial pivoting", 1);
    set(ax(2), 'XScale', 'log', 'YScale', 'log', 'XDir', 'reverse', 'YLim', [1e-18 10]);
    legend(ax(2), 'Location', 'northwest', 'Box', 'off');
end
function s = best(f)
    s = Inf; f();
    for k = 1:3, t = tic; f(); s = min(s, toc(t)); end
end
