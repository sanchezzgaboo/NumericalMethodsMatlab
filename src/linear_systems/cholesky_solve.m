function [x, L] = cholesky_solve(A, b)
%CHOLESKY_SOLVE Solves A*x = b for a symmetric positive definite matrix.
%   [x, L] = cholesky_solve(A, b) factors A = L*L' and does two triangular
%   solves. It needs about half of the operations of LU.
    n = size(A, 1);
    if size(A, 2) ~= n || size(b, 1) ~= n
        error('linear:size', 'A must be square and have as many rows as b.');
    end
    if norm(A - A', 1) > 1e-12*norm(A, 1), error('linear:symmetric', 'A must be symmetric.'); end
    L = zeros(n);
    for j = 1:n
        d = A(j, j) - L(j, 1:j-1)*L(j, 1:j-1)';
        if d <= 0, error('linear:definite', 'A is not positive definite.'); end
        L(j, j) = sqrt(d);
        rows = j+1:n;
        L(rows, j) = (A(rows, j) - L(rows, 1:j-1)*L(j, 1:j-1)')/L(j, j);
    end
    x = back_substitution(L', forward_substitution(L, b));
end
