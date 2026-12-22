function [fval, exitflag, nCone] = cone_lp(f, A, b, lb, ub, lp_solver)
% cone_lp Solve a star-set LP over the predicates that its objective depends on.
%
%   [fval, exitflag] = cone_lp(f, A, b, lb, ub, lp_solver) minimises f*x subject
%   to A*x <= b and lb <= x <= ub, with the same result as the full LP. lpsolver
%   calls it for every LP, so there is no need to call it directly.
%
%   Relaxing a neuron appends a predicate y to a star, and rows that bound y by
%   the neuron's input. The rows belong to their last predicate. An LP needs only
%   its *cone*: the predicates in f and, repeatedly, those in the rows that belong
%   to a predicate already in the cone. In a graph network this is the k-hop
%   neighbourhood of a node, in a CNN the receptive field of a pixel.
%
%   Leaving rows out can only lower the minimum, so the result is always sound.
%   It is also exact: the solution is extended to the predicates that were left
%   out, layer by layer, and returned only if it satisfies every row. For the
%   rows of a relaxation this always works. Rows that cut the star, such as a
%   half-space or an exact split, can stop it; the predicates involved then join
%   the cone and the LP is solved again.
%
%   exitflag is empty when the cone covers more than half of the predicates, or
%   when the full LP is needed for another reason. nCone is the size of the cone. A
%   star without rows is a box, and its minimum is computed directly.
%
%   fval = cone_lp(F, A, b, lb, ub, lp_solver) minimises F(i, :)*x for every row i.
%   The cones are put side by side in a few large, sparse LPs, which saves the
%   fixed cost of a solver call per row. fval(i) is NaN where the row needs an LP
%   of its own. Use lp_mins, which takes care of those.
%
%   See also lpsolver, lp_mins

fval = []; exitflag = []; nCone = 0;
n = size(A, 2);
s = structure(A, b, lb, ub);
if numel(f) > n
    fval = many(double(f), s, lp_solver);
    return;
end
if isempty(s), return; end
f = double(f(:));

cone = false(n, 1);
front = find(f);
for attempt = 1:8
    % close the cone over the rows that belong to it
    while ~isempty(front)
        cone(front) = true;
        [next, ~] = find(s.parents(:, front));
        next = unique(next(:));
        front = next(~cone(next));
    end
    nCone = nnz(cone);
    if nCone > n/2 && ~isempty(s.A), return; end

    cols = find(cone);
    rows = find(cone(s.owner));
    x = zeros(n, 1);
    if isempty(rows)
        x(cols) = s.lb(cols);
        up = cols(f(cols) < 0);
        x(up) = s.ub(up);
        if ~all(isfinite(x)), return; end
        flag = "l1";
    else
        try
            [~, flag, xc] = lpsolver(f(cols)', s.A(rows, cols), s.b(rows), [], [], ...
                s.lb(cols), s.ub(cols), lp_solver, 'full');
        catch
            return;
        end
        if ~ismember(flag, {'l1', 'g5'})
            % proven infeasible without the other rows, so infeasible with them. With
            % infinite bounds, the flag can also mean unbounded: use the full LP
            finite = all(isfinite(s.lb(cols))) && all(isfinite(s.ub(cols)));
            if finite && ismember(flag, {'l-5', 'g3', 'g4', 'g110'}), exitflag = flag; end
            return;
        end
        x(cols) = xc;
    end

    [ok, front] = extend(s, x, cone);
    if ok
        fval = f'*x;
        exitflag = flag;
        return;
    end
end
end


function fval = many(F, s, lp_solver)
% Minimum of every row of F, NaN where the cone LP does not give it
K = size(F, 1); n = size(F, 2);
fval = nan(K, 1);
if isempty(s), return; end
F = F';
cone = sparse(F ~= 0);
while true                                   % close all cones at once
    next = cone | (s.parents*double(cone) > 0);
    if nnz(next) == nnz(cone), break; end
    cone = next;
end
size_ = full(sum(cone, 1));
todo = find(size_ > 0 & (size_ <= n/2 | isempty(s.A)));
while ~isempty(todo)
    % as many cones as fit into one LP
    fit = cumsum(size_(todo)) <= 4000 & (1:numel(todo))*n <= 2e7;
    fit(1) = true;
    k = todo(fit); todo = todo(~fit);
    [col, i] = find(cone(:, k));
    col = col(:); i = i(:);
    at = sub2ind([n numel(k)], col, i);
    G = F(:, k); f = full(G(at));
    id = zeros(n, numel(k)); id(at) = 1:numel(at);
    [row, r] = find(cone(s.owner, k));
    row = row(:); r = r(:);
    if isempty(row)
        x = s.lb(col); up = f < 0; x(up) = s.ub(col(up));
        if ~all(isfinite(x)), continue; end
    else
        [e, c, v] = find(s.A(row, :));
        e = e(:); c = c(:); v = v(:);
        B = sparse(e, id(sub2ind(size(id), c, r(e))), v, numel(row), numel(at));
        try
            [~, flag, x] = lpsolver(f', B, s.b(row), [], [], s.lb(col), s.ub(col), lp_solver, 'full');
        catch
            continue;
        end
        if ~ismember(flag, {'l1', 'g5'}), continue; end
    end
    X = zeros(n, numel(k)); X(at) = x;
    ok = extend(s, X, full(cone(:, k)));
    best = accumarray(i, f.*x(:), [numel(k) 1]);
    fval(k(ok)) = best(ok);
end
end


function [ok, blocked] = extend(s, X, cone)
% Give the predicates outside the cone values that satisfy all their rows, for
% every column of X. ok says for which columns this worked. For a single column,
% the predicates without a possible value are returned in blocked.
K = size(X, 2);
ok = true(1, K); blocked = [];
place = zeros(size(X, 1), 1);
tol = 1e-6;                                  % absolute, as for the rows of an LP solver
for k = 1:numel(s.level)
    y = s.level{k}; m = numel(y);
    lo = repmat(s.lb(y), 1, K); hi = repmat(s.ub(y), 1, K);
    if k > 1
        place(y) = 1:m;
        R = s.levelRows{k}; own = s.owner(R);
        V = (s.b(R) - s.A(R, :)*X + s.coef(R).*X(own, :))./s.coef(R);
        up = s.coef(R) > 0;
        hi = min(hi, grouped(place(own(up)), V(up, :), [m K], @min, inf));
        lo = max(lo, grouped(place(own(~up)), V(~up, :), [m K], @max, -inf));
    end
    open = ~cone(y, :);
    bad = open & lo > hi + tol;
    ok = ok & ~any(bad, 1);
    if ~any(ok), blocked = y(bad(:, 1)); return; end
    mid = (lo + hi)/2;                       % any value between the two will do
    none = isinf(lo) & isinf(hi); mid(none) = 0;
    only = isinf(lo) & ~isinf(hi); mid(only) = hi(only);
    only = isinf(hi) & ~isinf(lo); mid(only) = lo(only);
    Y = X(y, :); Y(open) = mid(open); X(y, :) = Y;
end
% a large coefficient turns a small gap between lo and hi into a violated row
if isempty(s.A), return; end
bad = full(s.A*X) > s.b + tol & ~cone(s.owner, :);
ok = ok & ~any(bad, 1);
if ~any(ok), blocked = unique(s.owner(bad(:, 1))); end
end


function M = grouped(i, V, shape, fun, fill)
% M(p, k) = fun of V(i == p, k), or fill
M = fill*ones(shape);
if isempty(i), return; end                   % accumarray refuses empty indices
K = shape(2); i = full(i(:)); V = full(V);
k = repmat(1:K, numel(i), 1);
M = accumarray([repmat(i, K, 1), k(:)], V(:), shape, fun, fill);
end


function s = structure(A, b, lb, ub)
% Which predicate each row belongs to, and the order to fill predicates in. Kept
% between calls, since a star is queried many times in a row. Empty if the
% predicate bounds alone are contradictory or not reliable.
persistent key value
if ~isempty(key) && isequal(key{1}, A) && isequal(key{2}, b) ...
        && isequal(key{3}, lb) && isequal(key{4}, ub)
    s = value; return;
end
key = {A, b, lb, ub}; value = []; s = [];

n = size(A, 2);
S = sparse(double(A)); r = full(double(b(:)));
if isempty(lb), lo = -inf(n, 1); else, lo = full(double(lb(:))); end
if isempty(ub), hi = inf(n, 1); else, hi = full(double(ub(:))); end

% rows with one coefficient are bounds
count = full(sum(S ~= 0, 2));
if any(r(count == 0) < 0), return; end
one = find(count == 1);
if ~isempty(one)
    [i, j, c] = find(S(one, :));
    i = i(:); j = j(:); c = c(:);
    % dividing a cut by a tiny coefficient magnifies rounding errors: use the full LP
    if any(abs(c) < 1e-6), return; end
    v = r(one(i))./c;
    hi = min(hi, grouped(j(c > 0), v(c > 0), [n 1], @min, inf));
    lo = max(lo, grouped(j(c < 0), v(c < 0), [n 1], @max, -inf));
end
if any(lo > hi), return; end

s.lb = lo; s.ub = hi;
keep = count > 1;
if ~any(keep)                                % a box, such as the input set
    s.A = sparse(0, n); s.b = zeros(0, 1); s.coef = s.b; s.owner = s.b;
    s.parents = sparse(n, n) > 0; s.level = {(1:n)'}; s.levelRows = {s.b};
    value = s; return;
end
s.A = S(keep, :); s.b = r(keep);
m = size(s.A, 1);
[i, j, c] = find(s.A);
i = i(:); j = j(:); c = c(:);
s.owner = accumarray(i, j, [m 1], @max);
last = j == s.owner(i);
s.coef = zeros(m, 1); s.coef(i(last)) = c(last);
i = i(~last); j = j(~last);
s.parents = sparse(j, s.owner(i), 1, n, n) > 0;

% level of a predicate: one more than the highest level among its parents
[p, q] = find(s.parents);
p = p(:); q = q(:);
depth = ones(n, 1);
while true
    new = ones(n, 1);
    if ~isempty(q), new = max(new, accumarray(q, depth(p) + 1, [n 1], @max, 1)); end
    if isequal(new, depth), break; end
    depth = new;
end
s.level = cell(max(depth), 1); s.levelRows = s.level;
for k = 1:max(depth)
    s.level{k} = find(depth == k);
    s.levelRows{k} = find(depth(s.owner) == k);
end
value = s;
end
