function I = trapezoid(x, y)
%TRAPEZOID Integral of equally spaced samples, composite trapezoidal rule.
%   Error O(h^2).
    h = uniform_step(x, y);
    I = h*(sum(y) - (y(1) + y(end))/2);
end
