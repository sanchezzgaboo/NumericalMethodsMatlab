function x = back_substitution(U, b)
%BACK_SUBSTITUTION Solves U*x = b for an upper triangular matrix U.
    n = size(U, 1);
    if size(U, 2) ~= n || size(b, 1) ~= n
        error('linear:size', 'U must be square and have as many rows as b.');
    end
    if any(diag(U) == 0), error('linear:singular', 'U has a zero on the diagonal.'); end
    x = zeros(size(b));
    for i = n:-1:1
        x(i, :) = (b(i, :) - U(i, i+1:n)*x(i+1:n, :))/U(i, i);
    end
end
