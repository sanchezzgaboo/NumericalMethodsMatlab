function [x, info] = false_position(f, interval, tol, maxIter, variant)
%FALSE_POSITION Root of f inside [a, b] using the secant line of the bracket.
%   [x, info] = false_position(f, [a b], tol, maxIter, variant)
%   variant = "classic"  one end can get stuck, which makes it slow
%             "illinois" (default) halves the value of the stuck end
%   Stops when |f(x)| or the step is smaller than tol.
    arguments
        f function_handle
        interval (1,2) double {mustBeFinite}
        tol (1,1) double {mustBePositive} = 1e-12
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 200
        variant (1,1) string {mustBeMember(variant, ["classic", "illinois"])} = "illinois"
    end
    a = interval(1); b = interval(2);
    fa = f(a); fb = f(b); evals = 2;
    if fa * fb > 0
        error('roots:bracket', 'f(a) and f(b) must have opposite signs.');
    end
    history = zeros(maxIter, 1); converged = false; side = 0; xOld = Inf;
    for k = 1:maxIter
        if fa == fb, x = a; fx = fa; history(k) = x; converged = (fx == 0); break, end
        x = b - fb * (b - a)/(fb - fa);
        fx = f(x); evals = evals + 1;
        history(k) = x;
        if abs(fx) < tol || abs(x - xOld) < tol
            converged = true; break
        end
        if fa * fx < 0
            b = x; fb = fx;
            if variant == "illinois" && side == -1, fa = fa/2; end
            side = -1;
        else
            a = x; fa = fx;
            if variant == "illinois" && side == 1, fb = fb/2; end
            side = 1;
        end
        xOld = x;
    end
    info = struct('iterations', k, 'evaluations', evals, 'converged', converged, ...
        'history', history(1:k), 'residual', abs(fx));
end
