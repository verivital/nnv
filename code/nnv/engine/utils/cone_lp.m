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
%   when the full LP is needed for another reason. nCone is the size of the cone.
%
%   See also lpsolver

fval = []; exitflag = []; nCone = 0;
n = numel(f);
s = structure(A, b, lb, ub);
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
    if nCone > n/2, return; end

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
            % proven infeasible without the other rows, so infeasible with them
            if ismember(flag, {'l-5', 'g3', 'g4', 'g110'}), exitflag = flag; end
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


function [ok, blocked] = extend(s, x, cone)
% Give the predicates outside the cone values that satisfy all their rows. The
% ones for which there is no value are returned in blocked.
n = numel(x);
blocked = [];
for k = 1:numel(s.level)
    y = s.level{k};
    y = y(~cone(y));
    lo = s.lb; hi = s.ub;
    if k > 1
        R = s.levelRows{k};
        v = (s.b(R) - s.A(R, :)*x + s.coef(R).*x(s.owner(R)))./s.coef(R);
        up = s.coef(R) > 0;
        hi = min(hi, accumarray(s.owner(R(up)), v(up), [n 1], @min, inf));
        lo = max(lo, accumarray(s.owner(R(~up)), v(~up), [n 1], @max, -inf));
    end
    blocked = y(lo(y) > hi(y) + 1e-6*(1 + abs(hi(y))));
    if ~isempty(blocked), break; end
    mid = (lo + hi)/2;                       % any value between the two will do
    mid(isinf(lo) & isinf(hi)) = 0;
    mid(isinf(lo) & ~isinf(hi)) = hi(isinf(lo) & ~isinf(hi));
    mid(isinf(hi) & ~isinf(lo)) = lo(isinf(hi) & ~isinf(lo));
    x(y) = mid(y);
end
ok = isempty(blocked);
end


function s = structure(A, b, lb, ub)
% Which predicate each row belongs to, and the order to fill predicates in. Kept
% between calls, since a star is queried many times in a row. Empty if the
% predicate bounds alone are contradictory.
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
    v = r(one(i))./c;
    hi = min(hi, accumarray(j(c > 0), v(c > 0), [n 1], @min, inf));
    lo = max(lo, accumarray(j(c < 0), v(c < 0), [n 1], @max, -inf));
end
if any(lo > hi) || ~any(count > 1), return; end

s.lb = lo; s.ub = hi;
keep = count > 1;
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
