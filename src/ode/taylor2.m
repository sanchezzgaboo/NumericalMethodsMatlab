function [t, y] = taylor2(f, ft, fy, tspan, y0, n)
%TAYLOR2 Solves y' = f(t, y) with the Taylor method of order 2. Error O(h^2).
%   [t, y] = taylor2(f, ft, fy, [t0 tf], y0, n)
%   ft and fy are the partial derivatives of f. For systems, fy returns the
%   Jacobian matrix.
    [t, y, h] = ode_grid(f, tspan, y0, n);
    for k = 1:n
        slope = f(t(k), y(:, k));
        second = ft(t(k), y(:, k)) + fy(t(k), y(:, k))*slope;
        y(:, k+1) = y(:, k) + h*slope + h^2/2*second;
    end
end
