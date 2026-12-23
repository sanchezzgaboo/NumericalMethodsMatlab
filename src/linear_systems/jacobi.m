function [x, info] = jacobi(A, b, x0, tol, maxIter)
%JACOBI Iterative solution of A*x = b using only values of the last iteration.
%   [x, info] = jacobi(A, b, x0, tol, maxIter)
%   Converges if A is strictly diagonally dominant.
%   Stops when norm(b - A*x)/norm(b) < tol.
    arguments
        A (:,:) double
        b (:,1) double
        x0 (:,1) double = zeros(size(b))
        tol (1,1) double {mustBePositive} = 1e-10
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 10000
    end
    d = full(diag(A));
    if any(d == 0), error('linear:diagonal', 'A has a zero on the diagonal.'); end
    x = x0; r = b - A*x; scale = max(norm(b), realmin);
    history = zeros(maxIter, 1); converged = false;
    for k = 1:maxIter
        x = x + r./d;
        r = b - A*x;
        history(k) = norm(r)/scale;
        if history(k) < tol, converged = true; break, end
        if ~isfinite(history(k)), break, end
    end
    info = struct('iterations', k, 'converged', converged, 'residuals', history(1:k));
end
