function [x, info] = newton_system(F, J, x0, tol, maxIter)
%NEWTON_SYSTEM Solves F(x) = 0 for several equations and unknowns.
%   [x, info] = newton_system(F, J, x0, tol, maxIter)
%   F returns a column vector and J its Jacobian matrix. If J is [], the
%   Jacobian is approximated with forward differences.
%   Stops when the step or the residual (infinity norm) is smaller than tol.
    arguments
        F function_handle
        J
        x0 (:,1) double {mustBeFinite}
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 100
    end
    if isempty(J), J = @(x) numeric_jacobian(F, x); end
    x = x0; r = F(x); steps = zeros(maxIter, 1); converged = norm(r, inf) == 0; k = 0;
    while ~converged && k < maxIter
        dx = lu_solve(J(x), -r);
        x = x + dx; r = F(x);
        k = k + 1; steps(k) = norm(dx, inf);
        converged = steps(k) < tol || norm(r, inf) < tol;
    end
    info = struct('iterations', k, 'converged', converged, ...
        'steps', steps(1:k), 'residual', norm(r, inf));
end

function J = numeric_jacobian(F, x)
    F0 = F(x); n = numel(x); J = zeros(numel(F0), n);
    for j = 1:n
        h = sqrt(eps)*max(1, abs(x(j)));
        xh = x; xh(j) = xh(j) + h;
        J(:, j) = (F(xh) - F0)/h;
    end
end
