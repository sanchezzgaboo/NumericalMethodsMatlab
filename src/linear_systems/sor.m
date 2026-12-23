function [x, info] = sor(A, b, omega, x0, tol, maxIter)
%SOR Successive over-relaxation for A*x = b.
%   [x, info] = sor(A, b, omega, x0, tol, maxIter)
%   Each component is moved omega times its Gauss-Seidel correction before
%   computing the next one. It needs 0 < omega < 2. A good omega can reduce
%   the iterations by an order of magnitude.
%   In matrix form: (D/omega + L)*dx = b - A*x.
    arguments
        A (:,:) double
        b (:,1) double
        omega (1,1) double {mustBeGreaterThan(omega, 0), mustBeLessThan(omega, 2)}
        x0 (:,1) double = zeros(size(b))
        tol (1,1) double {mustBePositive} = 1e-10
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 10000
    end
    d = diag(A);
    if any(d == 0), error('linear:diagonal', 'A has a zero on the diagonal.'); end
    M = tril(A, -1) + diag(d)/omega;
    x = x0; r = b - A*x; scale = max(norm(b), realmin);
    history = zeros(maxIter, 1); converged = false;
    for k = 1:maxIter
        x = x + M\r;   % M is triangular: this is one sweep over the components
        r = b - A*x;
        history(k) = norm(r)/scale;
        if history(k) < tol, converged = true; break, end
        if ~isfinite(history(k)), break, end
    end
    info = struct('iterations', k, 'converged', converged, 'residuals', history(1:k));
end
