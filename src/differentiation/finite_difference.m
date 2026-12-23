function d = finite_difference(f, x, h, scheme)
%FINITE_DIFFERENCE Derivative of the function f at x with step h.
%   d = finite_difference(f, x, h, scheme)
%   scheme = "forward"   first derivative, error O(h)
%            "backward"  first derivative, error O(h)
%            "central"   first derivative, error O(h^2) (default)
%            "five"      first derivative with five points, error O(h^4)
%            "second"    second derivative, error O(h^2)
%   A very small h is worse, because rounding errors grow as eps/h.
    arguments
        f function_handle
        x double
        h (1,1) double {mustBePositive} = 1e-5
        scheme (1,1) string {mustBeMember(scheme, ["forward", "backward", "central", "five", "second"])} = "central"
    end
    switch scheme
        case "forward",  d = (f(x + h) - f(x))/h;
        case "backward", d = (f(x) - f(x - h))/h;
        case "central",  d = (f(x + h) - f(x - h))/(2*h);
        case "five",     d = (f(x - 2*h) - 8*f(x - h) + 8*f(x + h) - f(x + 2*h))/(12*h);
        case "second",   d = (f(x + h) - 2*f(x) + f(x - h))/h^2;
    end
end
