function [x, info] = muller(f, x0, x1, x2, tol, maxIter)
%MULLER Real or complex root of f using a parabola through three points.
%   [x, info] = muller(f, x0, x1, x2, tol, maxIter)
%   Order of convergence 1.84. It can reach complex roots from real starting
%   points. Stops when the step or |f(x)| is smaller than tol.
    arguments
        f function_handle
        x0 (1,1) double
        x1 (1,1) double
        x2 (1,1) double
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 100
    end
    f0 = f(x0); f1 = f(x1); f2 = f(x2); evals = 3; x = x2;
    history = zeros(maxIter, 1); converged = (f2 == 0); k = 0;
    while ~converged && k < maxIter
        h0 = x1 - x0; h1 = x2 - x1;
        d0 = (f1 - f0)/h0; d1 = (f2 - f1)/h1;
        a = (d1 - d0)/(h1 + h0);
        b = a*h1 + d1;
        root = sqrt(complex(b^2 - 4*a*f2));
        den = b + root;
        if abs(b - root) > abs(den), den = b - root; end
        if den == 0 || ~isfinite(den)
            warning('roots:muller', 'The parabola has no usable root at x = %g.', real(x));
            break
        end
        x = x2 - 2*f2/den;
        x0 = x1; f0 = f1; x1 = x2; f1 = f2;
        x2 = x; f2 = f(x); evals = evals + 1;
        k = k + 1; history(k) = x;
        converged = abs(x2 - x1) < tol || abs(f2) < tol;
    end
    if abs(imag(x)) <= 1e-12*max(1, abs(x)), x = real(x); end
    info = struct('iterations', k, 'evaluations', evals, 'converged', converged, ...
        'history', history(1:k), 'residual', abs(f2));
end
