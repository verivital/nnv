% test_cone_lp
% lpsolver solves star-set LPs over the predicates that the objective depends on.
% Every test compares with the LP over all predicates, lpsolver(..., 'full').
% To run: results = runtests('test_cone_lp')

%% Test 1: relaxed ReLU network with local connections
rng(0);
S = local_net(@PosLin.reach, 60, 3);
check_ranges(S);
[~, flag, n] = cone_lp(S.V(30, 2:end), S.C, S.d, S.predicate_lb, S.predicate_ub, 'linprog');
assert(~isempty(flag) && n < S.nVar/4);

%% Test 2: smooth activations
rng(1);
check_ranges(local_net(@LogSig.reach, 40, 2));
check_ranges(local_net(@TanSig.reach, 40, 2));

%% Test 3: a half-space on the input still counts
rng(2);
n = 40;
B = Star(-ones(n, 1), ones(n, 1));
B = B.intersectHalfSpace([1 1 zeros(1, n-2)], -1.5);   % ties inputs 1 and 2
W = eye(n) + circshift(eye(n), 1, 2);
S = PosLin.reach(B.affineMap(W, zeros(n, 1)), 'approx-star');
check_ranges(S);
T = S.intersectHalfSpace(-S_row(n, 5), -1.5);
check_ranges(T);
assert(T.getMin(5, 'linprog') > 1.5 - 1e-6);

%% Test 4: emptiness
rng(3);
S = local_net(@PosLin.reach, 40, 2);
assert(~S.isEmptySet);
top = S.getMax(7, 'linprog');
assert(~is_empty(S.intersectHalfSpace(-S_row(40, 7), -(top - 1e-2))));
assert(is_empty(S.intersectHalfSpace(-S_row(40, 7), -(top + 1e-2))));

%% Test 5: two cuts that exclude each other
S = Star(-ones(40, 1), ones(40, 1));
S = S.affineMap(eye(40) + circshift(eye(40), 1, 2), zeros(40, 1));
S = S.intersectHalfSpace(S_row(40, 9), 0.3);
assert(~S.isEmptySet);
assert(is_empty(S.intersectHalfSpace(-S_row(40, 9), -0.4)));

%% Test 6: a bound tighter than the star is not lost
% y >= x and y <= 0 only hold for x <= 0, so dropping y would be wrong.
n = 40;
C = zeros(2, n); C(1, [1 n]) = [1 -1]; C(2, [2 n]) = [0 1]; d = [0; 0];
f = zeros(1, n); f(1) = -1;
lb = -ones(n, 1); ub = ones(n, 1);
[v, flag] = lpsolver(f, C, d, [], [], lb, ub);
assert(ismember(flag, ["l1", "g5", "g2"]) && abs(v) < 1e-6);

%% Test 7: random constraint systems agree with the full LP
rng(4);
for k = 1:30
    n = 30;
    C = full(sprand(20, n, 0.06)); C(C ~= 0) = randn(nnz(C), 1);
    d = 0.3*rand(20, 1) - 0.05;
    f = zeros(1, n); f(randi(n)) = randn;
    [a, fa] = lpsolver(f, C, d, [], [], -ones(n, 1), ones(n, 1));
    [b, fb] = lpsolver(f, C, d, [], [], -ones(n, 1), ones(n, 1), 'linprog', 'full');
    good = ["l1", "g5", "g2"];
    assert(ismember(fa, good) == ismember(fb, good));
    if ismember(fa, good), assert(abs(a - b) < 1e-5); end
end

%% Test 8: convolutional network on an ImageStar
rng(5);
im = rand(8, 8);
IS = ImageStar(im - 0.1, im + 0.1);
L = Conv2DLayer('c', randn(3, 3, 1, 2), zeros(1, 1, 2), [1 1 1 1], [1 1], [1 1]);
R = L.reach_star_single_input(IS);
P = PosLin.reach(R.toStar, 'approx-star');
check_ranges(P);

%% Test 9: graph network on a GraphStar
rng(6);
N = 36; F = 2;
path = diag(ones(5, 1), 1); path = path + path';
A = kron(path, eye(6)) + kron(eye(6), path) + eye(N); A = A ./ sum(A, 2);
X = randn(N, F);
L1 = GCNLayer('g1', randn(F, F), zeros(F, 1)); L2 = GCNLayer('g2', randn(F, F), zeros(F, 1));
R1 = ReluLayer(); R2 = ReluLayer();
gnn = GNN({L1, R1, L2, R2}, A);
opts = struct; opts.reachMethod = 'approx-star';
G = gnn.reach(GraphStar(X, -0.2*ones(N, F), 0.2*ones(N, F)), opts);
if iscell(G), G = G{1}; end
[lb, ub] = G.getRange(20, 1);
f = reshape(G.V(20, 1, 2:end), 1, []);
a = lpsolver(f, G.C, G.d, [], [], G.pred_lb, G.pred_ub, 'linprog', 'full') + G.V(20, 1, 1);
b = -lpsolver(-f, G.C, G.d, [], [], G.pred_lb, G.pred_ub, 'linprog', 'full') + G.V(20, 1, 1);
assert(abs(lb - a) < 1e-5 && abs(ub - b) < 1e-5);

%% Test 10: single precision, and switching it off
rng(7);
S = local_net(@PosLin.reach, 40, 2);
f = S.V(3, 2:end);
on = lpsolver(single(f), single(S.C), single(S.d), [], [], single(S.predicate_lb), single(S.predicate_ub));
setenv('NNV_CONE_LP', '0');
off = lpsolver(f, S.C, S.d, [], [], S.predicate_lb, S.predicate_ub);
setenv('NNV_CONE_LP', '');
assert(abs(on - off) < 1e-4);

%% Test 11: many objectives in one LP
rng(8);
S = local_net(@PosLin.reach, 40, 3);
F = S.V(any(S.V(:, 2:end), 2), 2:end); F = [F; -F];   % neurons that are not dead
v = cone_lp(F, S.C, S.d, S.predicate_lb, S.predicate_ub, 'linprog');
assert(nnz(isnan(v)) == 0);                       % none left for the full LP
w = lp_mins([F; 0*F(1, :)], S.C, S.d, S.predicate_lb, S.predicate_ub, 'linprog');
assert(isequal(v, w(1:end-1)) && w(end) == 0);
for i = 1:7:numel(v)
    a = lpsolver(F(i, :), S.C, S.d, [], [], S.predicate_lb, S.predicate_ub, 'linprog', 'full');
    assert(abs(a - v(i)) < 1e-5);
end

%% Test 12: many objectives, with cuts in the way
rng(9);
S = local_net(@PosLin.reach, 40, 2);
S = S.intersectHalfSpace(S_row(40, 5) + S_row(40, 20), S.getMax(5, 'linprog')/2);
check_ranges(S);

%% Test 13: many objectives on an empty set
S = local_net(@PosLin.reach, 40, 1);
C = [S.C; S.V(3, 2:end); -S.V(3, 2:end)]; d = [S.d; 0; -1];
failed = false;
try
    lp_mins(S.V(:, 2:end), C, d, S.predicate_lb, S.predicate_ub, 'linprog');
catch
    failed = true;
end
assert(failed);

%% Test 14: the minimum over a box needs no solver
B = Star(-rand(40, 1), rand(40, 1));
W = randn(60, 40);
v = cone_lp(W, B.C, B.d, B.predicate_lb, B.predicate_ub, 'no solver');
assert(max(abs(v + abs(W)*ones(40, 1))) < 1e-12);
[v1, flag] = cone_lp(W(1, :), B.C, B.d, B.predicate_lb, B.predicate_ub, 'no solver');
assert(abs(v1 - v(1)) < 1e-12 && strcmp(flag, 'l1'));

%% Test 15: a set without elements has empty ranges
% LstmLayer starts from ImageStar(), a placeholder without pixels.
I = ImageStar();
[lo, hi] = I.getRanges();
assert(isempty(lo) && isempty(hi) && I.isEmptySet());

%% Test 16: the benchmark, with the same bounds on every network
% Max pooling compares pixels with a feasibility LP. Pixels that ReLU sets to zero
% tie, the solver's tolerance decides, and either answer is sound but gives another
% relaxation. The bounds of that network are only compared with samples.
addpath(fullfile(nnvroot(), 'code', 'nnv', 'examples', 'NN', 'ConeLP'));
T = cone_lp_benchmark();
pooled = contains(T.Network, 'max pool');
assert(all(T.MaxDifference(~pooled) < 1e-5));
assert(all(T.Contained));
assert(max(T.SpeedUp) > 5);

%% Test 17: a cut made of rounding noise does not cut the star
% The row 1e-17*x1 <= -1e-18 is noise. The solver ignores it, and so must the cone.
n = 20; lb = -ones(n, 1); ub = ones(n, 1);
A = zeros(1, n); A(1) = 1e-17;
[~, flag] = cone_lp([1 zeros(1, n-1)], A, -1e-18, lb, ub, 'linprog');
assert(isempty(flag));                           % left to the full LP
v = cone_lp([eye(n); -eye(n)], A, -1e-18, lb, ub, 'linprog');
assert(all(isnan(v)));

%% Test 18: an unbounded cone is not reported as infeasible
% Solvers can answer "infeasible or unbounded" for the part without the other rows.
n = 20; A = [eye(n); -eye(n)] + [zeros(n, 1) 0.1*ones(n, n-1); zeros(n, n)];
[~, flag] = cone_lp([1 zeros(1, n-1)], A, ones(2*n, 1), [], [], 'linprog');
assert(~ismember(flag, {'l-2', 'l-5', 'g3', 'g4', 'g110'}));

%% Test 19: contradictory rows with large values are not called feasible
% x1 + x2 <= 1e6 and x1 + x2 >= 1e6 + 0.5, and the same with a large coefficient
n = 20; lb = -2e6*ones(n, 1); ub = -lb;
for c = [1 1e6]
    A = zeros(2, n); A(1, 1:2) = [c c]; A(2, 1:2) = [-c -c];
    b = [1e6; -(1e6 + 0.5)];
    [~, flag] = cone_lp(zeros(1, n), A, b, lb, ub, 'linprog');
    assert(isempty(flag) || ~ismember(flag, {'l1', 'g5'}));
    [~, flag] = cone_lp([zeros(1, n-1) 1], A, b, lb, ub, 'linprog');
    assert(isempty(flag) || ~ismember(flag, {'l1', 'g5'}));
    v = cone_lp([zeros(n-2, 2) eye(n-2); zeros(n-2, 2) -eye(n-2)], A, b, lb, ub, 'linprog');
    assert(all(isnan(v)));
    S = Star([zeros(n, 1) eye(n)], A, b, lb, ub);
    assert(S.isEmptySet);
end

%% Functions
function S = local_net(act, n, layers)
% Each neuron sees itself and its right neighbour, as in a graph or an image.
    S = Star(-ones(n, 1), ones(n, 1));
    for k = 1:layers
        W = diag(randn(n, 1)) + circshift(eye(n), 1, 2).*randn(n);
        S = act(S.affineMap(W, 0.2*randn(n, 1)), 'approx-star');
    end
end

function yes = is_empty(S)
% intersectHalfSpace returns [] when it finds the set empty
    yes = isempty(S) || S.isEmptySet;
end

function r = S_row(n, i)
    r = zeros(1, n); r(i) = 1;
end

function check_ranges(S)
    lb = S.getMins(1:S.dim, [], [], 'linprog'); ub = S.getMaxs(1:S.dim, [], [], 'linprog');
    for i = 1:3:S.dim
        f = S.V(i, 2:end);
        a = lpsolver(f, S.C, S.d, [], [], S.predicate_lb, S.predicate_ub, 'linprog', 'full') + S.V(i, 1);
        b = -lpsolver(-f, S.C, S.d, [], [], S.predicate_lb, S.predicate_ub, 'linprog', 'full') + S.V(i, 1);
        assert(abs(lb(i) - a) < 1e-5 && abs(ub(i) - b) < 1e-5);
    end
end
