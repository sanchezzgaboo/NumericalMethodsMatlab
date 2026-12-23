function [x, info] = bisection(f, interval, tol, maxIter)
%BISECTION Root of f inside [a, b] by repeated halving.
%   [x, info] = bisection(f, [a b], tol, maxIter)
%   f(a) and f(b) must have opposite signs. The error is halved in each
%   iteration, so convergence is linear but guaranteed for continuous f.
%   Stops when half of the interval is smaller than tol.
    arguments
        f function_handle
        interval (1,2) double {mustBeFinite}
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 200
    end
    a = interval(1); b = interval(2);
    fa = f(a); fb = f(b); evals = 2;
    if fa * fb > 0
        error('roots:bracket', 'f(a) and f(b) must have opposite signs.');
    end
    history = zeros(maxIter, 1); converged = false;
    for k = 1:maxIter
        x = a + (b - a)/2;
        fx = f(x); evals = evals + 1;
        history(k) = x;
        if fa == 0, x = a; history(k) = x; fx = fa; end
        if fb == 0, x = b; history(k) = x; fx = fb; end
        if fx == 0 || abs(b - a)/2 < tol
            converged = true; break
        end
        if fa * fx < 0
            b = x;
        else
            a = x; fa = fx;
        end
    end
    info = struct('iterations', k, 'evaluations', evals, 'converged', converged, ...
        'history', history(1:k), 'residual', abs(fx));
end
