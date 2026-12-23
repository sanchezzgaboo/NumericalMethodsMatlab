function y = forward_substitution(L, b)
%FORWARD_SUBSTITUTION Solves L*y = b for a lower triangular matrix L.
    n = size(L, 1);
    if size(L, 2) ~= n || size(b, 1) ~= n
        error('linear:size', 'L must be square and have as many rows as b.');
    end
    if any(diag(L) == 0), error('linear:singular', 'L has a zero on the diagonal.'); end
    y = zeros(size(b));
    for i = 1:n
        y(i, :) = (b(i, :) - L(i, 1:i-1)*y(1:i-1, :))/L(i, i);
    end
end
