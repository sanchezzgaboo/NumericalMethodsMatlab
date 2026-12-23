function I = simpson13(x, y)
%SIMPSON13 Integral of equally spaced samples, composite Simpson 1/3 rule.
%   Error O(h^4). The number of intervals must be even.
    h = uniform_step(x, y); n = numel(y) - 1;
    if mod(n, 2) ~= 0, error('integration:intervals', 'Simpson 1/3 needs an even number of intervals, not %d.', n); end
    I = h/3*(y(1) + 4*sum(y(2:2:n)) + 2*sum(y(3:2:n-1)) + y(end));
end
