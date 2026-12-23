function [x, info] = secant(f, x0, x1, tol, maxIter)
%SECANT Root of f from two starting points, without the derivative.
%   [x, info] = secant(f, x0, x1, tol, maxIter)
%   Order of convergence 1.618 near a simple root, with one evaluation of f
%   per iteration. Stops when the step or |f(x)| is smaller than tol.
    arguments
        f function_handle
        x0 (1,1) double {mustBeFinite}
        x1 (1,1) double {mustBeFinite}
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 100
    end
    f0 = f(x0); f1 = f(x1); evals = 2; x = x1;
    history = zeros(maxIter, 1); converged = (f1 == 0); k = 0;
    while ~converged && k < maxIter
        if f1 == f0
            warning('roots:secant', 'The secant line is horizontal at x = %g.', x);
            break
        end
        x = x1 - f1 * (x1 - x0)/(f1 - f0);
        x0 = x1; f0 = f1;
        x1 = x;  f1 = f(x); evals = evals + 1;
        k = k + 1; history(k) = x;
        converged = abs(x1 - x0) < tol || abs(f1) < tol;
    end
    info = struct('iterations', k, 'evaluations', evals, 'converged', converged, ...
        'history', history(1:k), 'residual', abs(f1));
end
