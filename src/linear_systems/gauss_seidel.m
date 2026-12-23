function [x, info] = gauss_seidel(A, b, x0, tol, maxIter)
%GAUSS_SEIDEL Iterative solution of A*x = b using each new value at once.
%   [x, info] = gauss_seidel(A, b, x0, tol, maxIter)
%   Converges if A is strictly diagonally dominant or symmetric positive
%   definite. It is SOR with omega = 1.
    arguments
        A (:,:) double
        b (:,1) double
        x0 (:,1) double = zeros(size(b))
        tol (1,1) double {mustBePositive} = 1e-10
        maxIter (1,1) double {mustBeInteger, mustBePositive} = 10000
    end
    [x, info] = sor(A, b, 1, x0, tol, maxIter);
end
