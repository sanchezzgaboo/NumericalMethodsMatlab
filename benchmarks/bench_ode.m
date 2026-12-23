function fig = bench_ode
%BENCH_ODE Error of the methods for initial value problems, and stability.
    f = @(t, y) y - t.^2 + 1; exact = @(t) (t + 1).^2 - 0.5*exp(t);
    ft = @(t, y) -2*t; fy = @(t, y) 1; I = [0 2]; y0 = 0.5;
    N = 2.^(2:11); E = zeros(numel(N), 4);
    for i = 1:numel(N)
        n = N(i);
        [~, a] = euler_explicit(f, I, y0, n); [~, b] = taylor2(f, ft, fy, I, y0, n);
        [~, c] = rk2_midpoint(f, I, y0, n);   [~, d] = rk4(f, I, y0, n);
        E(i, :) = abs([a(end) b(end) c(end) d(end)] - exact(2));
    end
    tol = 10.^(-(2:12)); ev = zeros(size(tol)); er = ev;
    for i = 1:numel(tol)
        [~, y, info] = rk45(f, I, y0, tol(i)); ev(i) = info.evaluations; er(i) = abs(y(end) - exact(2));
    end
    names = ["Euler", "Taylor 2", "Midpoint RK2", "RK4"]; cost = [1 3 2 4];
    [fig, ax] = new_figure(["Cost to reach an accuracy", "Stability: y' = -20y with h = 0.11"], ...
        ["Evaluations of f and its derivatives", "t"], ["Error at t = 2", "y"]);
    for i = 1:4, add_series(ax(1), N*cost(i), max(E(:, i), 1e-16), names(i), i); end
    add_series(ax(1), ev, max(er, 1e-16), "Adaptive RK45", 5);
    set(ax(1), 'XScale', 'log', 'YScale', 'log', 'YLim', [1e-16 10]);
    legend(ax(1), 'Location', 'southwest', 'Box', 'off');
    g = @(t, y) -20*y; q = linspace(0, 1.1, 300);
    plot(ax(2), q, exp(-20*q), 'Color', [0.1 0.1 0.1], 'LineWidth', 2.2, 'DisplayName', 'Exact');
    [t, u] = euler_explicit(g, [0 1.1], 1, 10); add_series(ax(2), t, u, "Euler", 1);
    [t, v] = rk4(g, [0 1.1], 1, 10); add_series(ax(2), t, v, "RK4", 4);
    legend(ax(2), 'Location', 'northwest', 'Box', 'off');
end
