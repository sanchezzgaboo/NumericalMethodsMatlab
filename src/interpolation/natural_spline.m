function [yq, coefs] = natural_spline(x, y, xq)
%NATURAL_SPLINE Natural cubic spline through (x, y), evaluated at xq.
%   [yq, coefs] = natural_spline(x, y, xq)
%   Row i of coefs is [a b c d] for a + b*t + c*t^2 + d*t^3 with t = xq - x(i).
%   The second derivative is zero at both ends. MATLAB's spline uses the
%   not-a-knot condition, so both differ near the ends.
    x = x(:); y = y(:); n = numel(x);
    if numel(y) ~= n || n < 3, error('interp:size', 'x and y need the same length, at least 3.'); end
    h = diff(x);
    if any(h <= 0), error('interp:order', 'x must be strictly increasing.'); end
    slope = diff(y)./h;
    % Tridiagonal system for c = y''/2 at the interior nodes (Thomas algorithm)
    m = n - 2;
    lower = h(1:m); main = 2*(h(1:m) + h(2:m+1)); upper = h(2:m+1);
    rhs = 3*(slope(2:m+1) - slope(1:m));
    for i = 2:m
        w = lower(i)/main(i-1);
        main(i) = main(i) - w*upper(i-1);
        rhs(i) = rhs(i) - w*rhs(i-1);
    end
    c = zeros(n, 1);
    for i = m:-1:1
        c(i+1) = (rhs(i) - upper(i)*c(i+2))/main(i);
    end
    b = slope - h.*(2*c(1:n-1) + c(2:n))/3;
    d = diff(c)./(3*h);
    coefs = [y(1:n-1), b, c(1:n-1), d];
    if any(xq(:) < x(1) | xq(:) > x(n))
        error('interp:range', 'xq must be inside the interval of the data.');
    end
    i = discretize(xq, x);
    t = xq - reshape(x(i), size(xq));
    pick = @(col) reshape(coefs(i, col), size(xq));
    yq = pick(1) + t.*(pick(2) + t.*(pick(3) + t.*pick(4)));
end
