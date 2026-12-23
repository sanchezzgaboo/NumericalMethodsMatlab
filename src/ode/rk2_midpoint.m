function [t, y] = rk2_midpoint(f, tspan, y0, n)
%RK2_MIDPOINT Solves y' = f(t, y) with the midpoint method. Error O(h^2).
%   [t, y] = rk2_midpoint(f, [t0 tf], y0, n)
    [t, y, h] = ode_grid(f, tspan, y0, n);
    for k = 1:n
        k1 = f(t(k), y(:, k));
        k2 = f(t(k) + h/2, y(:, k) + h/2*k1);
        y(:, k+1) = y(:, k) + h*k2;
    end
end
