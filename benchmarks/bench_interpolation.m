function fig = bench_interpolation
%BENCH_INTERPOLATION Runge function with polynomials and with a spline.
    f = @(x) 1./(1 + 25*x.^2); q = linspace(-1, 1, 1000);
    equi = @(n) linspace(-1, 1, n); cheb = @(n) -cos((2*(1:n) - 1)*pi/(2*n));
    [fig, ax] = new_figure(["Runge function with 11 nodes", "Error against number of nodes"], ...
        ["x", "Number of nodes"], ["y", "Maximum error"]);
    x = equi(11); z = cheb(11); inside = abs(q) <= max(z);
    plot(ax(1), q, f(q), 'Color', [0.1 0.1 0.1], 'LineWidth', 2.2, 'DisplayName', 'Exact');
    add_series(ax(1), q, newton_interp(x, f(x), q), "Polynomial, equispaced", 2);
    add_series(ax(1), q(inside), newton_interp(z, f(z), q(inside)), "Polynomial, Chebyshev", 1);
    add_series(ax(1), q, natural_spline(x, f(x), q), "Natural spline", 3);
    set(ax(1), 'YLim', [-0.5 2.2]); legend(ax(1), 'Location', 'north', 'Box', 'off');
    N = 5:4:41; E = zeros(numel(N), 3);
    for i = 1:numel(N)
        x = equi(N(i)); z = cheb(N(i));
        E(i, :) = [max(abs(newton_interp(x, f(x), q) - f(q))), ...
                   max(abs(newton_interp(z, f(z), q) - f(q))), ...
                   max(abs(natural_spline(x, f(x), q) - f(q)))];
    end
    add_series(ax(2), N, E(:, 1), "Polynomial, equispaced", 2);
    add_series(ax(2), N, E(:, 2), "Polynomial, Chebyshev", 1);
    add_series(ax(2), N, E(:, 3), "Natural spline", 3);
    set(ax(2), 'YScale', 'log'); legend(ax(2), 'Location', 'northwest', 'Box', 'off');
end
