function tests = test_methods
%TEST_METHODS Compares every function with exact solutions and with MATLAB.
%   Run it with: runtests('tests')
    tests = functiontests(localfunctions);
end

function setupOnce(~)
    addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src')));
end

% ---------------------------------------------------------------- roots
function test_roots_agree(t)
    f = @(x) x.^3 - x - 2; df = @(x) 3*x.^2 - 1; ref = fzero(f, 1.5);
    x = [bisection(f, [1 2]), false_position(f, [1 2]), ...
         false_position(f, [1 2], 1e-12, 500, "classic"), ...
         fixed_point(@(x) (x + 2)^(1/3), 1.5), newton_raphson(f, df, 1.5), ...
         secant(f, 1, 2), muller(f, 1, 1.5, 2)];
    verifyEqual(t, x, ref*ones(1, 7), 'AbsTol', 1e-10);
end
function test_bracket_edges(t)
    verifyEqual(t, bisection(@(x) x - 1, [1 3]), 1, 'AbsTol', 1e-12);
    verifyEqual(t, bisection(@(x) x - 3, [1 3]), 3, 'AbsTol', 1e-12);
    verifyEqual(t, false_position(@(x) x - 1, [1 3]), 1, 'AbsTol', 1e-12);
    verifyError(t, @() bisection(@(x) x^2 + 1, [0 1]), 'roots:bracket');
    verifyError(t, @() false_position(@(x) x^2 + 1, [0 1]), 'roots:bracket');
end
function test_newton_multiplicity(t)
    f = @(x) (x - 1)^3*(x + 2); df = @(x) 3*(x - 1)^2*(x + 2) + (x - 1)^3;
    [~, plain] = newton_raphson(f, df, 2, 1e-14);
    [x, modified] = newton_raphson(f, df, 2, 1e-14, 100, 3);
    verifyEqual(t, x, 1, 'AbsTol', 1e-4);
    verifyLessThan(t, modified.iterations, plain.iterations);
end
function test_zero_derivative_is_reported(t)
    verifyWarning(t, @() newton_raphson(@(x) x^2 - 1, @(x) 2*x, 0), 'roots:derivative');
end
function test_divergence_is_reported(t)
    [~, info] = fixed_point(@(x) x^3 + 2, 2, 1e-12, 50);
    verifyFalse(t, info.converged);
end
function test_muller_complex(t)
    x = muller(@(x) x^2 + 1, 0, 0.5, 1);
    verifyEqual(t, abs(imag(x)), 1, 'AbsTol', 1e-10);
end
function test_newton_system(t)
    F = @(x) [x(1)^2 + x(2)^2 - 4; x(1)*x(2) - 1]; J = @(x) [2*x(1) 2*x(2); x(2) x(1)];
    a = newton_system(F, J, [2; 0.3]); b = newton_system(F, [], [2; 0.3]);
    verifyEqual(t, F(a), [0; 0], 'AbsTol', 1e-11);
    verifyEqual(t, a, b, 'AbsTol', 1e-9);
end

% ------------------------------------------------------- linear systems
function test_direct_methods(t)
    rng(1); A = randn(40); b = randn(40, 1); ref = A\b;
    for p = ["none", "partial", "scaled"]
        verifyEqual(t, gauss_elimination(A, b, p), ref, 'AbsTol', 1e-8);
    end
    verifyEqual(t, lu_solve(A, [b 2*b]), [ref 2*ref], 'AbsTol', 1e-9);
    [L, U, P] = lu_partial(A);
    verifyEqual(t, L*U, P*A, 'AbsTol', 1e-12);
    verifyTrue(t, istril(L) && istriu(U));
end
function test_pivot_is_needed(t)
    A = [0 1; 1 1]; b = [1; 2];
    verifyEqual(t, gauss_elimination(A, b), [1; 1], 'AbsTol', 1e-14);
    verifyError(t, @() gauss_elimination(A, b, "none"), 'linear:singular');
    verifyError(t, @() gauss_elimination([1 2; 2 4], b), 'linear:singular');
end
function test_cholesky(t)
    rng(2); B = randn(30); A = B*B' + 30*eye(30); b = randn(30, 1);
    [x, L] = cholesky_solve(A, b);
    verifyEqual(t, x, A\b, 'AbsTol', 1e-12);
    verifyEqual(t, L, chol(A, 'lower'), 'AbsTol', 1e-11);
    verifyError(t, @() cholesky_solve([1 2; 2 1], [1; 1]), 'linear:definite');
end
function test_iterative_methods(t)
    A = gallery('tridiag', 20); A = full(A) + eye(20); b = (1:20)'; ref = A\b;
    x1 = jacobi(A, b); x2 = gauss_seidel(A, b); x3 = sor(A, b, 1.1);
    verifyEqual(t, [x1 x2 x3], [ref ref ref], 'AbsTol', 1e-7);
end
function test_sor_matches_component_formula(t)
    A = [4 -1 0; -1 4 -1; 0 -1 4]; b = [1; 2; 3]; w = 1.3; x = zeros(3, 1);
    for i = 1:3
        x(i) = (1 - w)*x(i) + w/A(i,i)*(b(i) - A(i, [1:i-1 i+1:3])*x([1:i-1 i+1:3]));
    end
    verifyEqual(t, sor(A, b, w, zeros(3, 1), 1e-10, 1), x, 'AbsTol', 1e-15);
end

% -------------------------------------------------------- interpolation
function test_polynomials(t)
    x = [0 1 2.5 4 5]; p = [2 -1 0 3 1]; y = polyval(p, x); q = linspace(0, 5, 7);
    verifyEqual(t, newton_interp(x, y, q), polyval(p, q), 'RelTol', 1e-11);
    verifyEqual(t, lagrange_interp(x, y, q), polyval(p, q), 'RelTol', 1e-11);
end
function test_add_node(t)
    x = [20 30 45 60 75 90]; y = [0.46 0.71 1.12 1.56 2.03 2.55];
    [~, T] = newton_coefficients(x, y);
    verifyEqual(t, newton_add_node(T, x, 105, 2.98), newton_coefficients([x 105], [y 2.98]), 'AbsTol', 1e-15);
    verifyError(t, @() newton_add_node(T, x, 45, 1), 'interp:repeated');
end
function test_spline(t)
    x = [0 1 2.5 4 5]; y = sin(x); q = linspace(0, 5, 101);
    [s, c] = natural_spline(x, y, q);
    verifyEqual(t, natural_spline(x, y, x), y, 'AbsTol', 1e-14);
    verifyEqual(t, size(s), size(q));
    h = diff(x)';                                  % slope and curvature continuity
    verifyEqual(t, c(1:3,2) + 2*c(1:3,3).*h(1:3) + 3*c(1:3,4).*h(1:3).^2, c(2:4,2), 'AbsTol', 1e-13);
    verifyEqual(t, 2*c(1:3,3) + 6*c(1:3,4).*h(1:3), 2*c(2:4,3), 'AbsTol', 1e-13);
    verifyEqual(t, [c(1,3), 2*c(4,3) + 6*c(4,4)*h(4)], [0 0], 'AbsTol', 1e-13);
end
function test_least_squares(t)
    rng(3); x = linspace(-1, 2, 50)'; y = 1 - 2*x + 3*x.^2 + 0.1*randn(50, 1);
    verifyEqual(t, least_squares_poly(x, y, 2), polyfit(x, y, 2), 'AbsTol', 1e-12);
end

% ---------------------------------------- differentiation, integration
function test_differences(t)
    verifyEqual(t, finite_difference(@sin, 1, 1e-6, "forward"), cos(1), 'AbsTol', 1e-5);
    verifyEqual(t, finite_difference(@sin, 1, 1e-6, "backward"), cos(1), 'AbsTol', 1e-5);
    verifyEqual(t, finite_difference(@sin, 1, 1e-5, "central"), cos(1), 'AbsTol', 1e-9);
    verifyEqual(t, finite_difference(@sin, 1, 1e-3, "five"), cos(1), 'AbsTol', 1e-11);
    verifyEqual(t, finite_difference(@sin, 1, 1e-4, "second"), -sin(1), 'AbsTol', 1e-6);
end
function test_sampled_derivative(t)
    x = 0:0.1:2; [d, dd] = sampled_derivative(x.^2, 0.1);
    verifyEqual(t, d, 2*x, 'AbsTol', 1e-12);
    verifyEqual(t, dd, 2*ones(size(x)), 'AbsTol', 1e-10);
end
function test_integration(t)
    x = linspace(0, 3, 13); y = x.^3;
    verifyEqual(t, trapezoid(x, exp(x)), trapz(x, exp(x)), 'RelTol', 1e-14);
    verifyEqual(t, simpson13(x, y), 81/4, 'RelTol', 1e-14);
    verifyEqual(t, simpson38(x, y), 81/4, 'RelTol', 1e-14);
    verifyEqual(t, simpson38(x', y'), 81/4, 'RelTol', 1e-14);
    verifyError(t, @() simpson13(1:4, 1:4), 'integration:intervals');
    verifyError(t, @() trapezoid([0 1 3], [1 1 1]), 'integration:uniform');
    verifyEqual(t, romberg(@exp, 0, 1), exp(1) - 1, 'AbsTol', 1e-13);
    verifyEqual(t, gauss_legendre(@(x) x.^9 + x.^2, 0, 2, 5), 2^10/10 + 8/3, 'RelTol', 1e-13);
end

% ------------------------------------------------- differential equations
function test_ode_orders(t)
    f = @(t, y) y - t.^2 + 1; exact = 9 - 0.5*exp(2);      % y(0) = 0.5
    ft = @(t, y) -2*t; fy = @(t, y) 1;
    S = {@(n) euler_explicit(f, [0 2], 0.5, n), @(n) taylor2(f, ft, fy, [0 2], 0.5, n), ...
         @(n) rk2_midpoint(f, [0 2], 0.5, n), @(n) rk4(f, [0 2], 0.5, n)};
    expected = [1 2 2 4];
    for i = 1:4
        [~, a] = S{i}(80); [~, b] = S{i}(160);
        order = log2(abs(a(end) - exact)/abs(b(end) - exact));
        verifyEqual(t, order, expected(i), 'AbsTol', 0.1);
    end
end
function test_ode_system_and_adaptive(t)
    f = @(t, y) [y(2); -y(1)];
    [~, y] = rk4(f, [0 2*pi], [1; 0], 200);
    verifyEqual(t, y(:, end), [1; 0], 'AbsTol', 1e-6);
    [s, z, info] = rk45(f, [0 2*pi], [1; 0], 1e-9);
    verifyEqual(t, z(:, end), [1; 0], 'AbsTol', 1e-7);
    verifyEqual(t, s(end), 2*pi);
    verifyEqual(t, info.steps, numel(s) - 1);
end
