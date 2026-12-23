function h = uniform_step(x, y)
%UNIFORM_STEP Checks equally spaced samples and returns their spacing.
    if numel(x) ~= numel(y) || numel(x) < 2
        error('integration:size', 'x and y must have the same length, at least 2.');
    end
    if any(~isfinite(x)) || any(~isfinite(y)), error('integration:finite', 'The data has NaN or Inf.'); end
    dx = diff(x(:)); h = (x(end) - x(1))/(numel(x) - 1);
    if any(dx <= 0), error('integration:order', 'x must be strictly increasing.'); end
    if max(abs(dx - h)) > 1e-9*max(abs(x(:))) + 1e-9*h
        error('integration:uniform', 'The samples must be equally spaced.');
    end
end
