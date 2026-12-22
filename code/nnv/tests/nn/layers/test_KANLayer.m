% Tests for KANLayer
% Evaluation, constructors and all reachability methods. Networks and reference
% values come from an independent implementation (n2v), see
% tests/nn/kan/kan_reference.mat.

nets = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN', 'networks');
ref = load(fullfile(nnvroot, 'code', 'nnv', 'tests', 'nn', 'kan', 'kan_reference.mat'));
grid1 = [-1.5 -1 -0.5 0 0.5 1 1.5];              % order 1: 4 cells on [-1, 1]
hat = zeros(1, 1, 5); hat(1, 1, 3) = 1;          % one hat function around 0
hatLayer = KANLayer('hat', hat, grid1, 1);

%% Test 1: Constructor
L = KANLayer('kan', zeros(3, 2, 5), [grid1; grid1], 1);
assert(L.InputSize == 2 && L.OutputSize == 3 && strcmp(L.Name, 'kan'));
assert(isempty(L.BaseWeights) && L.isPiecewiseAffine());
L = KANLayer(zeros(3, 2, 5), [grid1; grid1], 1, ones(3, 2));
assert(~L.isPiecewiseAffine(), 'the SiLU branch is not piecewise affine');

%% Test 2: Inconsistent parameters are refused
assertFails(@() KANLayer(zeros(3, 2, 4), [grid1; grid1], 1));
assertFails(@() KANLayer(zeros(3, 2, 5), grid1, 1));
assertFails(@() KANLayer(zeros(1, 1, 5), fliplr(grid1), 1));
assertFails(@() KANLayer(zeros(3, 2, 5), [grid1; grid1], 1, ones(2, 3)));
assertFails(@() KANLayer(nan(1, 1, 5), grid1, 1));

%% Test 3: A single hat function
x = [-3 -0.5 -0.25 0 0.1 0.5 0.9 2];
y = hatLayer.evaluate(x);
assert(max(abs(y - max(0, 1 - abs(x) / 0.5))) < 1e-14);

%% Test 4: Evaluation agrees with n2v on and off the grid
names = fieldnames(ref);
for i = 1:numel(names)
    net = load_KAN_from_mat(fullfile(nets, [names{i} '.mat']));
    r = ref.(names{i});
    for j = 1:size(r.X, 2)
        assert(max(abs(net.evaluate(r.X(:, j)) - r.Y(:, j))) < 1e-10, ...
            '%s differs from n2v', names{i});
    end
end

%% Test 5: Exact star is the exact range
% The hat over [-0.25, 1] has the exact range [0, 1] and three pieces there.
S = hatLayer.reach(Star(-0.25, 1), 'exact-star');
[lo, hi] = hull(S);
assert(numel(S) == 3 && abs(lo) < 1e-9 && abs(hi - 1) < 1e-9);

%% Test 6: Approx star is sound and one star
S = hatLayer.reach(Star(-0.25, 1), 'approx-star');
[lo, hi] = hull(S);
assert(numel(S) == 1 && lo <= 1e-9 && hi >= 1 - 1e-9 && hi < 1 + 1e-6);

%% Test 7: The exact range of trained networks matches n2v
o = struct('reachMethod', 'exact-star');
net = load_KAN_from_mat(fullfile(nets, 'annulus_pwl.mat'));
r = ref.annulus_pwl;
S = net.reach(Star(r.lb, r.ub), o);
[lo, hi] = hull(S);
assert(numel(S) == r.stars, 'expected %d stars, got %d', r.stars, numel(S));
assert(max(abs([lo - r.lo; hi - r.hi])) < 1e-6);

%% Test 8: Approximate ranges contain the reference range
names = fieldnames(ref);
methods = {'approx-star', 'abs-dom'};
for i = 1:numel(names)
    net = load_KAN_from_mat(fullfile(nets, [names{i} '.mat']));
    r = ref.(names{i});
    for m = 1:numel(methods)
        S = net.reach(Star(r.lb, r.ub), struct('reachMethod', methods{m}));
        [lo, hi] = hull(S);
        assert(all(lo <= r.lo + 1e-9) && all(hi >= r.hi - 1e-9), ...
            '%s: %s misses attained outputs', names{i}, methods{m});
    end
end

%% Test 9: Splitting at the knots is tighter
r = ref.annulus_cubic;
net = load_KAN_from_mat(fullfile(nets, 'annulus_cubic.mat'));
[lo1, hi1] = hull(net.reach(Star(r.lb, r.ub), struct('reachMethod', 'approx-star')));
for i = 1:numel(net.Layers)
    net.Layers{i}.SplitKnots = true;
end
S = net.reach(Star(r.lb, r.ub), struct('reachMethod', 'approx-star'));
[lo2, hi2] = hull(S);
assert(numel(S) > 1 && all(hi2 - lo2 < hi1 - lo1));
assert(all(lo2 <= r.lo + 1e-9) && all(hi2 >= r.hi - 1e-9));

%% Test 10: The number of stars does not depend on the output width
% All edges leaving an input change piece at the same knots.
rng(1); count = zeros(1, 3); width = [1 4 16];
for i = 1:3
    L = KANLayer(rand(width(i), 2, 5), [grid1; grid1], 1);
    count(i) = numel(L.reach(Star([-0.7; -0.7], [0.7; 0.7]), 'exact-star'));
end
assert(isequal(count, [16 16 16]));

%% Test 11: Star budget
L = KANLayer(ones(1, 2, 5), [grid1; grid1], 1);
L.MaxStars = 5;
assertFails(@() L.reach(Star([-1; -1], [1; 1]), 'exact-star'));
L.SplitKnots = true;                             % approximate: relax the rest
assert(numel(L.reach(Star([-1; -1], [1; 1]), 'approx-star')) <= 5);

%% Test 12: Zonotope
Z = hatLayer.reach(Zono(0.375, 0.625), 'approx-zono');
[lo, hi] = Z.getBounds();
assert(isa(Z, 'Zono') && lo <= 0 && hi >= 1);

%% Test 13: ImageStar input is flattened
L = KANLayer(ones(1, 2, 5), [grid1; grid1], 1);
IS = ImageStar(zeros(1, 1, 2) - 0.2, zeros(1, 1, 2) + 0.2);
S = L.reach(IS, 'approx-star');
assert(isa(S, 'Star') && S.dim == 1);

%% Test 14: Point input
S = hatLayer.reach(Star(0.25, 0.25), 'approx-star');
[lo, hi] = hull(S);
assert(abs(lo - 0.5) < 1e-9 && abs(hi - 0.5) < 1e-9);

%% Test 15: Mixed networks and safety verification
fc = FullyConnectedLayer([1; -1], [0.1; 0]);
net = NN({hatLayer, fc, ReluLayer('relu')});
o = struct('reachMethod', 'exact-star');
% y1 = max(hat + 0.1, 0) lies in [0.1, 1.1] on [-0.25, 1]
assert(net.verify_safety(Star(-0.25, 1), HalfSpace([-1 0], -1.2), o, 0) == 1);
assert(net.verify_safety(Star(-0.25, 1), HalfSpace([-1 0], -1.0), o, 0) == 0);

%% Test 16: Exactness is reported per layer
net = NN({hatLayer});
assert(net.layer_reach_is_exact(hatLayer));
smooth = KANLayer(zeros(1, 1, 5), grid1, 1, 1);
assert(~net.layer_reach_is_exact(smooth), 'a KAN with a SiLU branch is relaxed');

%% Test 17: A smooth KAN never yields a false counterexample
% y = silu(x) is at least -0.2785, so y <= -0.279 is impossible. An exact-star
% request is relaxed, and the answer must not be "unsafe".
net = NN({KANLayer(zeros(1, 1, 5), grid1, 1, 1)});
r = net.verify_safety(Star(-2, 2), HalfSpace(1, -0.279), struct('reachMethod', 'exact-star'), 100);
assert(r ~= 0);

%% Test 18: At a knot, the derivative range has the slopes of both sides
sp = hatLayer.Spline;
for x = [-0.5 0 0.5]
    [lo, hi] = sp.derivativeRange(x, x);
    t = 2*(x <= 0) - 2*(x >= 0);                 % -2 and 2 at 0, else with a zero
    if x == 0, want = [-2 2]; else, want = sort([0 t]); end
    assert(isequal([lo hi], want));
end
[lo, hi] = sp.derivativeRange(-0.25, 0.25);
assert(isequal([lo hi], [-2 2]));
[lo, hi] = sp.derivativeRange(0.25, 0.25);
assert(isequal([lo hi], [-2 -2]));

function [lo, hi] = hull(S)
    lo = inf(S(1).dim, 1); hi = -lo;
    for i = 1:numel(S)
        [a, b] = S(i).getRanges();
        lo = min(lo, a); hi = max(hi, b);
    end
end

function assertFails(f)
    failed = false;
    try
        f();
    catch
        failed = true;
    end
    assert(failed, 'expected an error from %s', func2str(f));
end
