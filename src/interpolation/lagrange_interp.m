function yq = lagrange_interp(x, y, xq)
%LAGRANGE_INTERP Value at xq of the polynomial through (x, y), Lagrange form.
%   It is the same polynomial of newton_interp, written as a sum of basis
%   polynomials that are 1 at their node and 0 at the others.
    n = numel(x);
    if numel(y) ~= n, error('interp:size', 'x and y must have the same length.'); end
    if numel(unique(x)) < n, error('interp:repeated', 'The nodes must be different.'); end
    yq = zeros(size(xq));
    for i = 1:n
        basis = ones(size(xq));
        for j = [1:i-1, i+1:n]
            basis = basis.*(xq - x(j))/(x(i) - x(j));
        end
        yq = yq + y(i)*basis;
    end
end
