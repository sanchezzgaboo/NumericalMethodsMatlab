function fig = bench_differentiation
%BENCH_DIFFERENTIATION Error against step: truncation against rounding.
    h = logspace(-14, 0, 57); x = 1; f = @(x) exp(x).*sin(x);
    d1 = exp(x)*(sin(x) + cos(x)); d2 = 2*exp(x)*cos(x);
    scheme = ["forward", "central", "five", "second"];
    names = ["Forward, O(h)", "Central, O(h^2)", "Five points, O(h^4)", "Second derivative, O(h^2)"];
    exact = [d1 d1 d1 d2];
    [fig, ax] = new_figure("Derivatives of exp(x) sin(x) at x = 1", "Step h", "Relative error");
    for s = 1:4
        e = arrayfun(@(h) abs(finite_difference(f, x, h, scheme(s)) - exact(s))/abs(exact(s)), h);
        use = h >= 1e-14; if s == 4, use = h >= 1e-8; end   % below, only rounding noise
        add_series(ax, h(use), max(e(use), 1e-17), names(s), s);
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'YLim', [1e-15 1e3]);
    legend(ax, 'Location', 'northeast', 'Box', 'off');
end
