function [t, y] = euler_explicit(f, tspan, y0, n)
%EULER_EXPLICIT Solves y' = f(t, y) with n Euler steps. Global error O(h).
%   [t, y] = euler_explicit(f, [t0 tf], y0, n)
%   y has one row per variable and one column per time.
    [t, y, h] = ode_grid(f, tspan, y0, n);
    for k = 1:n
        y(:, k+1) = y(:, k) + h*f(t(k), y(:, k));
    end
end
