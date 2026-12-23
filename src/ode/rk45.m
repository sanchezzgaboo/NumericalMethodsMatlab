function [t, y, info] = rk45(f, tspan, y0, tol, maxSteps)
%RK45 Solves y' = f(t, y) choosing the step size (Dormand-Prince 5(4)).
%   [t, y, info] = rk45(f, [t0 tf], y0, tol, maxSteps)
%   Two solutions of order 5 and 4 share their evaluations. Their difference
%   estimates the error of each step, which is kept below
%   tol*max(1, |y|). It is the same pair used by MATLAB's ode45.
    arguments
        f function_handle
        tspan (1,2) double
        y0 (:,1) double
        tol (1,1) double {mustBePositive} = 1e-6
        maxSteps (1,1) double {mustBeInteger, mustBePositive} = 100000
    end
    [~, ~, H] = ode_grid(f, tspan, y0, 1);
    c = [0 1/5 3/10 4/5 8/9 1 1];
    A = [0 0 0 0 0 0
         1/5 0 0 0 0 0
         3/40 9/40 0 0 0 0
         44/45 -56/15 32/9 0 0 0
         19372/6561 -25360/2187 64448/6561 -212/729 0 0
         9017/3168 -355/33 46732/5247 49/176 -5103/18656 0
         35/384 0 500/1113 125/192 -2187/6784 11/84];
    e = [71/57600 0 -71/16695 71/1920 -17253/339200 22/525 -1/40]';
    t = tspan(1); y = y0; now = t; u = y0; h = H/100;
    K = zeros(numel(y0), 7); K(:, 1) = f(now, u); evals = 1; rejected = 0;
    while now < tspan(2)
        if numel(t) + rejected > maxSteps, error('ode:steps', 'Too many steps.'); end
        last = now + h >= tspan(2);
        if last, h = tspan(2) - now; end
        for s = 2:7
            v = u + h*K(:, 1:s-1)*A(s, 1:s-1)';
            K(:, s) = f(now + c(s)*h, v);
        end
        evals = evals + 6;
        err = max(abs(h*K*e)./(tol*max(1, max(abs(u), abs(v)))));
        if ~isfinite(err), err = 1e10; end
        if err <= 1
            if last, now = tspan(2); else, now = now + h; end
            u = v; t(end+1) = now; y(:, end+1) = u; %#ok<AGROW>
            K(:, 1) = K(:, 7);   % the last slope is the first one of the next step
        else
            rejected = rejected + 1;
            if h < 16*eps(max(abs(tspan))), error('ode:step', 'The step became too small at t = %g.', now); end
        end
        h = h*min(5, max(0.2, 0.9*max(err, 1e-10)^(-1/5)));
    end
    info = struct('steps', numel(t) - 1, 'rejected', rejected, 'evaluations', evals);
end
