function [I, nodes, weights] = gauss_legendre(f, a, b, n)
%GAUSS_LEGENDRE Integral of f from a to b with n optimal nodes.
%   [I, nodes, weights] = gauss_legendre(f, a, b, n)
%   Exact for polynomials up to degree 2n-1. The nodes are the eigenvalues
%   of a tridiagonal matrix (Golub-Welsch). f must accept vectors.
    if n < 1 || n ~= fix(n), error('integration:nodes', 'n must be a positive integer.'); end
    k = 1:n-1; beta = k./sqrt(4*k.^2 - 1);
    [V, D] = eig(diag(beta, 1) + diag(beta, -1));
    [t, order] = sort(diag(D));
    weights = (b - a)*V(1, order)'.^2;
    nodes = (a + b)/2 + (b - a)/2*t;
    I = sum(weights.*f(nodes));
end
