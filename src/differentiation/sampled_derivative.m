function [dy, ddy] = sampled_derivative(y, h)
%SAMPLED_DERIVATIVE First and second derivatives of equally spaced samples.
%   [dy, ddy] = sampled_derivative(y, h)
%   Central differences inside and one-sided formulas at both ends. All are
%   of order 2. y needs at least 4 samples.
    if ~isvector(y) || numel(y) < 4, error('diff:size', 'y must be a vector of at least 4 samples.'); end
    dy = zeros(size(y)); ddy = zeros(size(y)); i = 2:numel(y)-1;
    dy(i) = (y(i+1) - y(i-1))/(2*h);
    dy(1) = (-3*y(1) + 4*y(2) - y(3))/(2*h);
    dy(end) = (3*y(end) - 4*y(end-1) + y(end-2))/(2*h);
    ddy(i) = (y(i+1) - 2*y(i) + y(i-1))/h^2;
    ddy(1) = (2*y(1) - 5*y(2) + 4*y(3) - y(4))/h^2;
    ddy(end) = (2*y(end) - 5*y(end-1) + 4*y(end-2) - y(end-3))/h^2;
end
