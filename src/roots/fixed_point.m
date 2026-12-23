function [x, info] = fixed_point(g, x0, tol, maxIter)
%FIXED_POINT Solves x = g(x) by repeated substitution.
%   [x, info] = fixed_point(g, x0, tol, maxIter)
%   Converges near a solution where |g'(x)| < 1. The smaller |g'(x)|, the
%   faster. Stops when |g(x) - x| < tol.
    arguments
        g function_handle
        x0 (1,1) double {mustBeFinite}
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 500
    end
    x = x0; history = zeros(maxIter, 1); converged = false;
    for k = 1:maxIter
        xNew = g(x);
        step = abs(xNew - x);
        x = xNew; history(k) = x;
        if ~isfinite(x), break, end
        if step < tol, converged = true; break, end
    end
    info = struct('iterations', k, 'evaluations', k, 'converged', converged, ...
        'history', history(1:k), 'residual', step);
end
