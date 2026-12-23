function I = simpson38(x, y)
%SIMPSON38 Integral of equally spaced samples, composite Simpson 3/8 rule.
%   Error O(h^4). The number of intervals must be a multiple of 3.
    h = uniform_step(x, y); n = numel(y) - 1;
    if mod(n, 3) ~= 0, error('integration:intervals', 'Simpson 3/8 needs a multiple of 3 intervals, not %d.', n); end
    weights = 3*ones(size(y)); weights(1:3:end) = 2; weights([1 end]) = 1;
    I = 3*h/8*sum(weights.*y);
end
