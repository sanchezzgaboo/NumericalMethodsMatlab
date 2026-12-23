function yq = newton_interp(x, y, xq)
%NEWTON_INTERP Value at xq of the polynomial through (x, y), Newton form.
%   Degree n-1 for n points. Avoid it for many equispaced points (Runge).
    c = newton_coefficients(x, y);
    yq = c(end)*ones(size(xq));
    for k = numel(c)-1:-1:1
        yq = yq.*(xq - x(k)) + c(k);
    end
end
