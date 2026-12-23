function [I, info] = romberg(f, a, b, tol, maxLevels)
%ROMBERG Integral of f from a to b by extrapolating the trapezoidal rule.
%   [I, info] = romberg(f, a, b, tol, maxLevels)
%   Halves the step and cancels error terms with Richardson extrapolation.
%   Very efficient for smooth functions. f must accept vectors.
    arguments
        f function_handle
        a (1,1) double
        b (1,1) double
        tol (1,1) double {mustBePositive} = 1e-12
        maxLevels (1,1) double {mustBeInteger, mustBePositive} = 20
    end
    R = zeros(maxLevels); h = b - a;
    R(1, 1) = h/2*(f(a) + f(b)); evals = 2; converged = false; k = 1;
    for k = 2:maxLevels
        h = h/2; mid = a + h*(1:2:2^(k-1)-1);
        R(k, 1) = R(k-1, 1)/2 + h*sum(f(mid)); evals = evals + numel(mid);
        for j = 2:k
            R(k, j) = R(k, j-1) + (R(k, j-1) - R(k-1, j-1))/(4^(j-1) - 1);
        end
        % Three levels at least, so that a coincidence does not stop it early
        if k > 3 && abs(R(k, k) - R(k-1, k-1)) < tol, converged = true; break, end
    end
    I = R(k, k);
    info = struct('levels', k, 'evaluations', evals, 'converged', converged, 'table', R(1:k, 1:k));
end
