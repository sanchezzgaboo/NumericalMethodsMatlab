function [x, info] = gauss_elimination(A, b, pivoting)
%GAUSS_ELIMINATION Solves A*x = b by elimination and back substitution.
%   [x, info] = gauss_elimination(A, b, pivoting)
%   pivoting = "none"     fails or loses accuracy with small pivots
%              "partial"  (default) largest entry of the column
%              "scaled"   largest entry relative to its row
%   The cost is about 2n^3/3 operations.
    arguments
        A (:,:) double {mustBeFinite}
        b (:,1) double {mustBeFinite}
        pivoting (1,1) string {mustBeMember(pivoting, ["none", "partial", "scaled"])} = "partial"
    end
    n = size(A, 1);
    if size(A, 2) ~= n || numel(b) ~= n
        error('linear:size', 'A must be square and have as many rows as b.');
    end
    M = [A b]; scale = max(abs(A), [], 2); swaps = 0;
    if any(scale == 0), error('linear:singular', 'A has a row of zeros.'); end
    for k = 1:n
        if pivoting ~= "none"
            column = abs(M(k:n, k));
            if pivoting == "scaled", column = column./scale(k:n); end
            [~, p] = max(column); p = p + k - 1;
            if p ~= k
                M([k p], :) = M([p k], :); scale([k p]) = scale([p k]); swaps = swaps + 1;
            end
        end
        if M(k, k) == 0
            error('linear:singular', 'Zero pivot in column %d.', k);
        end
        rows = k+1:n;
        m = M(rows, k)/M(k, k);
        M(rows, k:end) = M(rows, k:end) - m*M(k, k:end);
    end
    x = back_substitution(M(:, 1:n), M(:, n+1));
    info = struct('swaps', swaps, 'residual', norm(b - A*x, inf)/max(norm(b, inf), realmin));
end
