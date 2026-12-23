function [t, y, h] = ode_grid(f, tspan, y0, n)
%ODE_GRID Checks the input of the fixed step methods and creates their arrays.
    if n < 1 || n ~= fix(n), error('ode:steps', 'n must be a positive integer.'); end
    if numel(tspan) ~= 2 || tspan(2) <= tspan(1), error('ode:interval', 'tspan must be [t0 tf] with t0 < tf.'); end
    y0 = y0(:);
    if ~isequal(size(f(tspan(1), y0)), size(y0))
        error('ode:size', 'f(t, y) must return a column vector of the size of y0.');
    end
    h = (tspan(2) - tspan(1))/n;
    t = linspace(tspan(1), tspan(2), n + 1);
    y = zeros(numel(y0), n + 1); y(:, 1) = y0;
end
