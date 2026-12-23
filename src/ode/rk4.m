function [t, y] = rk4(f, tspan, y0, n)
%RK4 Solves y' = f(t, y) with the classic Runge-Kutta method. Error O(h^4).
%   [t, y] = rk4(f, [t0 tf], y0, n)
    [t, y, h] = ode_grid(f, tspan, y0, n);
    for k = 1:n
        k1 = f(t(k),       y(:, k));
        k2 = f(t(k) + h/2, y(:, k) + h/2*k1);
        k3 = f(t(k) + h/2, y(:, k) + h/2*k2);
        k4 = f(t(k) + h,   y(:, k) + h*k3);
        y(:, k+1) = y(:, k) + h/6*(k1 + 2*k2 + 2*k3 + k4);
    end
end
