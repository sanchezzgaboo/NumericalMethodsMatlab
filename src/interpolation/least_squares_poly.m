function [p, info] = least_squares_poly(x, y, degree)
%LEAST_SQUARES_POLY Polynomial of a given degree that best fits noisy data.
%   [p, info] = least_squares_poly(x, y, degree)
%   p has the order of polyval, highest power first. The problem is solved
%   with the QR factorization, more accurate than the normal equations.
    x = x(:); y = y(:);
    if numel(x) ~= numel(y), error('interp:size', 'x and y must have the same length.'); end
    if degree < 0 || degree >= numel(x) || degree ~= fix(degree)
        error('interp:degree', 'The degree must be an integer from 0 to n-1.');
    end
    V = x.^(degree:-1:0);
    [Q, R] = qr(V, 'econ');
    p = back_substitution(R, Q'*y).';
    r = y - V*p.';
    info = struct('residual', norm(r), 'R2', 1 - sum(r.^2)/sum((y - mean(y)).^2));
end
