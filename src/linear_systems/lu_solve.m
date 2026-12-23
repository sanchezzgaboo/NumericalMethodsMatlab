function x = lu_solve(A, b)
%LU_SOLVE Solves A*x = b with lu_partial. b can have several columns.
    [L, U, P] = lu_partial(A);
    x = back_substitution(U, forward_substitution(L, P*b));
end
