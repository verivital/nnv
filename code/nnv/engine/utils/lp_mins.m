function fval = lp_mins(F, A, b, lb, ub, lp_solver)
% lp_mins Minimise F(i, :)*x subject to A*x <= b and lb <= x <= ub, for every row i.
%
%   fval = lp_mins(F, A, b, lb, ub, lp_solver) is the same as one call of lpsolver
%   per row and is much faster when the rows depend on few predicates, as the
%   outputs of graph and convolutional networks do. It raises an error if a row has
%   no optimal solution.
%
%   See also cone_lp, lpsolver

if isa(F, 'gpuArray') || isa(A, 'gpuArray')
    F = gather(F); A = gather(A); b = gather(b); lb = gather(lb); ub = gather(ub);
end
fval = nan(size(F, 1), 1);
none = ~any(F, 2);
fval(none) = 0;
todo = find(~none);
if numel(todo) > 1 && size(F, 2) > 16 && ~isempty(A) && size(A, 2) == size(F, 2) ...
        && ismember(lp_solver, {'linprog', 'glpk', 'gurobi'}) && ~strcmp(getenv('NNV_CONE_LP'), '0')
    fval(todo) = cone_lp(F(todo, :), A, b, lb, ub, lp_solver);
    todo = find(isnan(fval));
end
for i = todo(:)'
    [v, exitflag] = lpsolver(F(i, :), A, b, [], [], lb, ub, lp_solver);
    if ~ismember(exitflag, ["l1", "g5"])
        error("Cannot find an optimal solution, exitflag = " + string(exitflag));
    end
    fval(i) = v;
end
end
