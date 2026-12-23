function fig = bench_integration
%BENCH_INTEGRATION Error against evaluations for a smooth function.
    f = @(x) exp(-x).*sin(3*x); F = @(x) -exp(-x).*(sin(3*x) + 3*cos(3*x))/10;
    a = 0; b = 2; I = F(b) - F(a);
    N = 6*2.^(0:9); E = zeros(numel(N), 3);
    for i = 1:numel(N)
        x = linspace(a, b, N(i) + 1); y = f(x);
        E(i, :) = abs([trapezoid(x, y), simpson13(x, y), simpson38(x, y)] - I);
    end
    [~, r] = romberg(f, a, b, 1e-14, 9);
    romb = abs(diag(r.table) - I); re = 2.^(0:r.levels-1)' + 1;
    G = 2:12; g = arrayfun(@(n) abs(gauss_legendre(f, a, b, n) - I), G);
    [fig, ax] = new_figure("Integral of exp(-x) sin(3x) from 0 to 2", "Evaluations of f", "Absolute error");
    floorAt = @(e) max(e, 1e-17);
    add_series(ax, N + 1, floorAt(E(:, 1)), "Trapezoid", 1);
    add_series(ax, N + 1, floorAt(E(:, 2)), "Simpson 1/3", 2);
    add_series(ax, N + 1, floorAt(E(:, 3)), "Simpson 3/8", 3);
    add_series(ax, re, floorAt(romb), "Romberg", 4);
    add_series(ax, G, floorAt(g), "Gauss-Legendre", 5);
    set(ax, 'XScale', 'log', 'YScale', 'log', 'YLim', [1e-17 10]);
    legend(ax, 'Location', 'northeast', 'Box', 'off');
end
