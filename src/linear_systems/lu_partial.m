function [L, U, P] = lu_partial(A)
%LU_PARTIAL Factorization P*A = L*U with partial pivoting.
%   L is lower triangular with ones on its diagonal, U is upper triangular
%   and P is a permutation matrix. Factoring once allows solving for many
%   right-hand sides at a cost of about 2n^2 operations each.
    n = size(A, 1);
    if size(A, 2) ~= n, error('linear:size', 'A must be square.'); end
    U = A; L = eye(n); P = eye(n);
    for k = 1:n-1
        [~, p] = max(abs(U(k:n, k))); p = p + k - 1;
        if p ~= k
            U([k p], :) = U([p k], :); P([k p], :) = P([p k], :);
            L([k p], 1:k-1) = L([p k], 1:k-1);
        end
        if U(k, k) == 0, continue, end
        rows = k+1:n;
        L(rows, k) = U(rows, k)/U(k, k);
        U(rows, k:n) = U(rows, k:n) - L(rows, k)*U(k, k:n);
        U(rows, k) = 0;
    end
end
