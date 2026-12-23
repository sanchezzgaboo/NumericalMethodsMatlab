# Numerical Methods in MATLAB

The main algorithms of a numerical methods course, written from scratch in MATLAB, with tests and with figures that compare their accuracy and cost. No toolboxes are needed.

This is the MATLAB companion of [NumericalMethods](https://github.com/sanchezzgaboo/NumericalMethods), written in C++.

## Quick start

```matlab
setup                                             % adds src to the path
f = @(x) x.^3 - x - 2;
[x, info] = newton_raphson(f, @(x) 3*x.^2 - 1, 1.5)
[t, y] = rk4(@(t, y) -2*y, [0 3], 1, 50); plot(t, y)
```

Every function has its own help, for example `help rk45`.

## Which method to use

| Problem | First choice | Reason |
|---|---|---|
| Root, with derivative | `newton_raphson` | Quadratic convergence |
| Root, without derivative | `secant`, or `false_position` with a bracket | Fast; the bracket makes it safe |
| Dense linear system | `gauss_elimination`, or `lu_partial` for many right sides | Pivoting keeps the error small |
| Symmetric positive definite system | `cholesky_solve` | About half of the operations |
| Large sparse system | `sor` | Few iterations with a good omega |
| Curve through many points | `natural_spline` | No oscillations |
| Noisy data | `least_squares_poly` | Does not follow the noise |
| Integral of a smooth function | `gauss_legendre` | Fewest evaluations |
| Integral of measured data | `simpson13` | Order 4 with equally spaced samples |
| Differential equation | `rk4`, or `rk45` to choose the step by itself | Best accuracy for their cost |

## Methods and performance

In the figures with a logarithmic axis, an error of exactly zero is drawn at the bottom of the panel.

### Roots of equations

`bisection`, `false_position` (classic and Illinois), `fixed_point`, `newton_raphson` (simple and multiple roots), `secant`, `muller`, `newton_system`

![Error of the root finding methods](docs/figures/roots.png)

Bisection gains one bit per iteration. Newton, secant and Muller reach full precision in 4 to 8 iterations. Newton becomes slow at a multiple root, unless its multiplicity is given.

### Direct methods for linear systems

`gauss_elimination` (no pivoting, partial, scaled), `lu_partial`, `lu_solve`, `cholesky_solve`, `forward_substitution`, `back_substitution`

![Time and accuracy of the direct methods](docs/figures/linear.png)

The times are from one laptop and only their relation matters. MATLAB's backslash uses compiled libraries and is much faster, so use it for real work. The right panel shows why pivoting is necessary.

### Iterative methods for linear systems

`jacobi`, `gauss_seidel`, `sor`

![Convergence of the iterative methods](docs/figures/iterative.png)

For the Poisson equation, Gauss-Seidel needs half of the iterations of Jacobi, and SOR with the optimal omega needs about 8 times fewer than Gauss-Seidel.

### Interpolation and fitting

`newton_interp`, `newton_coefficients`, `newton_add_node`, `lagrange_interp`, `natural_spline`, `least_squares_poly`

![Interpolation of the Runge function](docs/figures/interpolation.png)

With equispaced nodes, a polynomial of high degree gets worse with more points (Runge phenomenon). Chebyshev nodes or a spline solve it.

### Differentiation

`finite_difference` (forward, backward, central, five points, second derivative), `sampled_derivative`

![Error of the finite differences against the step](docs/figures/differentiation.png)

A smaller step is not always better: below a certain value, rounding errors dominate.

### Integration

`trapezoid`, `simpson13`, `simpson38`, `romberg`, `gauss_legendre`

![Error of the integration rules](docs/figures/integration.png)

Gauss-Legendre reaches full precision with about 10 evaluations. Simpson needs thousands.

### Ordinary differential equations

`euler_explicit`, `taylor2`, `rk2_midpoint`, `rk4`, `rk45` (Dormand-Prince with adaptive step). All accept systems of equations.

![Accuracy and stability of the methods for differential equations](docs/figures/ode.png)

The right panel shows an unstable case: with the same step, the solution of Euler grows although the exact one goes to zero.

## Structure

| Folder | Content |
|---|---|
| `src` | The functions, by topic |
| `tests` | 21 tests against exact solutions and MATLAB functions |
| `benchmarks` | Programs that generate the figures |
| `docs/figures` | The figures of this page |
| `labs` | Reports of the first two laboratories, in Spanish |

```matlab
runtests('tests')                    % run the tests
cd benchmarks; run_all               % generate all the figures
cd benchmarks; run_all("ode")        % generate only one
```

MATLAB R2024b or later is recommended. The code was tested with R2024b and R2026b.

## Origin of the code

The methods come from the laboratories of the Scientific Computing course at Universidad de los Andes in 2026, done as a team by [sanchezzgaboo](https://github.com/sanchezzgaboo), [MateoF and gabrielavv06](https://github.com/sanchezzgaboo/NumericalMethodsMatlab/graphs/contributors). The functions of `src` were later rewritten with a common format, with help from Claude.

These were added after the course: `newton_system`, `cholesky_solve`, `least_squares_poly`, `romberg`, `gauss_legendre`, `rk45` and the five point derivative.

## Known limits

- `rk45` is explicit. Stiff equations need very small steps, or an implicit method.
- `simpson13` and `simpson38` need equally spaced samples and a number of intervals multiple of 2 and 3.
- The iterative methods may not converge if the matrix is not diagonally dominant or positive definite. Check `info.converged`.

## Pending

- [ ] Implicit methods for stiff equations
- [ ] Eigenvalues: power method and QR algorithm
- [ ] Conjugate gradient
- [ ] Boundary value problems and partial differential equations
