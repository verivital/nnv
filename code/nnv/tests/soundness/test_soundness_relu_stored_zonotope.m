% test_soundness_relu_stored_zonotope
% A star can carry an outer zonotope (Star.Z). Star.getZono returns it, and the
% plant models (NonLinearODE, DNonLinearODE, LinearODE_cora, HybridA) take the
% control inputs from there. So it has to contain every point of the star, also
% after a ReLU layer.
% To run: results = runtests('test_soundness_relu_stored_zonotope')

% u = |x| = max(x, 0) + max(-x, 0): both neurons are unstable on [-1, 1]
net = NN({FullyConnectedLayer([1; -1], [0; 0]), ReluLayer(), FullyConnectedLayer([1 1], 0)});
input = Star(-1, 1);
assert(~isempty(input.Z), 'the tests need an input star that carries a zonotope');

%% Test 1: control set of u = |x| contains [0, 1] for every method
methods = {'exact-star', 'approx-star', 'relax-star-range', 'relax-star-area', 'relax-star-random', 'relax-star-static'};
for i = 1:numel(methods)
    S = net.reach(input, struct('reachMethod', methods{i}, 'relaxFactor', 0.5));
    lo = inf; hi = -inf;
    for k = 1:numel(S)
        [l, u] = S(k).getZono.getBounds;
        lo = min(lo, l); hi = max(hi, u);
    end
    assert(lo <= 1e-6 && hi >= 1 - 1e-6, '%s: getZono gives [%g, %g], but u takes all values in [0, 1]', methods{i}, lo, hi);
end

%% Test 2: random stars, the zonotope contains the sampled outputs in random directions
rng(42);
for t = 1:20
    n = randi(4); m = randi(5);
    I = Star(-ones(n, 1), ones(n, 1)).affineMap(randn(m, n), 0.5 * randn(m, 1));
    X = I.V(:, 1) + I.V(:, 2:end) * (2 * rand(n, 500) - 1);
    S = PosLin.reach(I, 'approx-star');
    D = randn(50, m);
    [l, u] = S.getZono.affineMap(D, zeros(50, 1)).getBounds;
    Y = D * max(X, 0);
    assert(all(Y >= l - 1e-6, 'all') && all(Y <= u + 1e-6, 'all'), 'case %d: a reachable output lies outside getZono', t);
end

%% Test 3: without unstable neurons the zonotope is kept
I = Star([1; -2], [2; -1]);
S = PosLin.reach(I, 'approx-star');
assert(~isempty(S.Z), 'the zonotope is exact here and should stay');
[l, u] = S.Z.getBounds;
assert(all(abs(l - [1; 0]) < 1e-9) && all(abs(u - [2; 0]) < 1e-9));

%% Test 4: closed loop, dx/dt = u with u = |x| held for 1 s: x = 1 moves to 2, x = -1 to 0
plant = NonLinearODE(1, 1, @(x, u) u(1), 0.1, 1, 1);
U = net.reach(input, struct('reachMethod', 'approx-star'));
R = plant.stepReachStar(input, U);
[l, u] = R(end).getRange(1);
assert(l <= 1e-6 && u >= 2 - 1e-6, 'the plant reaches [%g, %g], but x(1) takes all values in [0, 2]', l, u);
