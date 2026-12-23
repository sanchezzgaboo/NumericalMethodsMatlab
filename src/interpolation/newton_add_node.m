function [c, table] = newton_add_node(table, x, xNew, yNew)
%NEWTON_ADD_NODE Adds one point to an existing divided difference table.
%   [c, table] = newton_add_node(table, x, xNew, yNew)
%   table is the second output of newton_coefficients for the nodes x. Only
%   one new diagonal is computed, which is the advantage over Lagrange.
    x = x(:);
    if any(x == xNew), error('interp:repeated', 'The new node already exists.'); end
    n = numel(x) + 1; x(n) = xNew;
    table(n, n) = 0; table(n, 1) = yNew;
    for j = 2:n
        i = n - j + 1;
        table(i, j) = (table(i+1, j-1) - table(i, j-1))/(x(n) - x(i));
    end
    c = table(1, :)';
end
