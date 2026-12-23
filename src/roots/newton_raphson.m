function [x, info] = newton_raphson(f, df, x0, tol, maxIter, multiplicity)
%NEWTON_RAPHSON Root of f using its derivative df.
%   [x, info] = newton_raphson(f, df, x0, tol, maxIter, multiplicity)
%   Quadratic convergence near a simple root. For a root of multiplicity m
%   it drops to linear, unless multiplicity = m is given (modified Newton).
%   Stops when the step or |f(x)| is smaller than tol.
    arguments
        f function_handle
        df function_handle
        x0 (1,1) double {mustBeFinite}
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 100
        multiplicity (1,1) double {mustBePositive} = 1
    end
    x = x0; fx = f(x); evals = 1;
    history = zeros(maxIter, 1); converged = (fx == 0); k = 0;
    while ~converged && k < maxIter
        slope = df(x); evals = evals + 1;
        if slope == 0 || ~isfinite(slope)
            warning('roots:derivative', 'The derivative is zero or not finite at x = %g.', x);
            break
        end
        step = multiplicity * fx/slope;
        x = x - step;
        fx = f(x); evals = evals + 1;
        k = k + 1; history(k) = x;
        converged = abs(step) < tol || abs(fx) < tol;
    end
    info = struct('iterations', k, 'evaluations', evals, 'converged', converged, ...
        'history', history(1:k), 'residual', abs(fx));
end
