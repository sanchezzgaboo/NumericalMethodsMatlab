function fig = bench_roots
%BENCH_ROOTS Error per iteration for a simple root and for a triple root.
    f = @(x) x.^3 - x - 2; df = @(x) 3*x.^2 - 1; r = fzero(f, 1.5);
    r = r - f(r)/df(r);
    tol = 1e-15; m = 60;
    [~, S{1}] = bisection(f, [1 2], tol, m);
    [~, S{2}] = false_position(f, [1 2], tol, m, "classic");
    [~, S{3}] = false_position(f, [1 2], tol, m, "illinois");
    [~, S{4}] = fixed_point(@(x) (x + 2)^(1/3), 1, tol, m);
    [~, S{5}] = newton_raphson(f, df, 1, tol, m);
    [~, S{6}] = secant(f, 1, 2, tol, m);
    [~, S{7}] = muller(f, 1, 1.5, 2, tol, m);
    names = ["Bisection", "False position", "Illinois", "Fixed point", "Newton", "Secant", "Muller"];
    [fig, ax] = new_figure(["Simple root: x^3 - x - 2 = 0", "Triple root: (x - 1)^3 (x + 2) = 0"], ...
        ["Iteration", "Iteration"], ["Absolute error", "Absolute error"]);
    for i = 1:7, draw(ax(1), S{i}.history, r, names(i), i); end
    xlim(ax(1), [0 45]);
    g = @(x) (x - 1).^3.*(x + 2); dg = @(x) 3*(x - 1).^2.*(x + 2) + (x - 1).^3;
    [~, a] = newton_raphson(g, dg, 2, 1e-30, 40);
    [~, b] = newton_raphson(g, dg, 2, 1e-30, 40, 3);
    draw(ax(2), a.history, 1, "Newton", 5);
    draw(ax(2), b.history, 1, "Newton with multiplicity 3", 1);
    for i = 1:2, set(ax(i), 'YScale', 'log', 'YLim', [1e-16 3]); legend(ax(i), 'Location', 'northeast', 'Box', 'off'); end
end
function draw(ax, history, r, name, slot)
    e = max(abs(history - r), 1.2e-16);   % zero cannot be drawn on a log axis
    last = find(e <= 5e-16, 1); if isempty(last), last = numel(e); end
    add_series(ax, (1:last)', e(1:last), name, slot);
end
