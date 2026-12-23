function [c, table] = newton_coefficients(x, y)
%NEWTON_COEFFICIENTS Divided differences of the points (x, y).
%   [c, table] = newton_coefficients(x, y)
%   c(k) multiplies (t - x1)...(t - x(k-1)). Column 1 of the table is y.
    x = x(:); y = y(:); n = numel(x);
    if numel(y) ~= n, error('interp:size', 'x and y must have the same length.'); end
    if numel(unique(x)) < n, error('interp:repeated', 'The nodes must be different.'); end
    table = zeros(n); table(:, 1) = y;
    for j = 2:n
        i = (1:n-j+1)';
        table(i, j) = (table(i+1, j-1) - table(i, j-1))./(x(i+j-1) - x(i));
    end
    c = table(1, :)';
end
