%% Soundness tests for KANLayer
% Random layers of order 1 to 3, with and without SiLU branch, on inputs inside
% and outside the spline grid. Every sampled output must lie in the reachable set.

rand('twister', 7); randn('state', 7);
cases = {1, false; 1, true; 2, true; 3, false; 3, true};
boxes = {[-0.4; 0.1], [0.3; 0.8]; [-2.5; 0.7], [-0.6; 2.6]; [1.7; 1.7], [2.4; 1.9]};

%% Test 1: Edge ranges and linear bounds
for c = 1:size(cases, 1)
    L = randomLayer(3, 2, cases{c, :});
    for b = 1:size(boxes, 1)
        [lb, ub] = boxes{b, :};
        [slope, offLo, offHi, lo, hi] = L.Spline.relax(lb, ub);
        for t = linspace(0, 1, 400)
            x = min(max(lb + t * (ub - lb), lb), ub);
            phi = L.Spline.edges(x);
            d = phi - slope .* x';
            assert(all(all(phi >= lo & phi <= hi)), 'edge range is unsound');
            assert(all(all(d >= offLo - 1e-14 & d <= offHi + 1e-14)), 'edge bound is unsound');
        end
        assert(all(all(offHi >= offLo)));
    end
end

%% Test 2: Edge bounds are tight
% The certified margin must be small next to the range itself.
L = randomLayer(3, 2, 3, true);
[lb, ub] = boxes{1, :};
[lo, hi] = L.Spline.range(lb, ub);
a = inf(3, 2); b = -a;
for t = linspace(0, 1, 5000)
    phi = L.Spline.edges(lb + t * (ub - lb));
    a = min(a, phi); b = max(b, phi);
end
assert(max(max(max(a - lo, hi - b))) < 0.01 * max(max(b - a)));

%% Test 3: Derivative ranges
for c = 1:size(cases, 1)
    L = randomLayer(2, 2, cases{c, :});
    for b = 1:size(boxes, 1)
        [lb, ub] = boxes{b, :};
        [lo, hi] = L.Spline.derivativeRange(lb, ub);
        for t = linspace(0.001, 0.999, 300)
            x = lb + t * (ub - lb);
            d = L.Spline.slopes(x);
            assert(all(all(d >= lo - 1e-12 & d <= hi + 1e-12)), 'derivative range is unsound');
        end
    end
end

%% Test 4: Star and Zono contain sampled outputs
for c = 1:size(cases, 1)
    L = randomLayer(2, 2, cases{c, :});
    for b = 1:size(boxes, 1)
        [lb, ub] = boxes{b, :};
        S = L.reach(Star(lb, ub), 'approx-star');
        Z = L.reach(Zono((lb + ub) / 2, diag((ub - lb) / 2)), 'approx-zono');
        [zl, zu] = Z.getBounds();
        for i = 1:40
            y = L.evaluate(lb + rand(2, 1) .* (ub - lb));
            assert(soundness_test_utils.verify_star_containment(S, y), 'approx-star is unsound');
            assert(all(y >= zl - 1e-9 & y <= zu + 1e-9), 'approx-zono is unsound');
        end
    end
end

%% Test 5: Two layers with exact splitting
% Inputs of the second layer are correlated and leave its grid.
A = randomLayer(2, 2, 1, false); B = randomLayer(2, 2, 1, false);
net = NN({A, B});
[lb, ub] = boxes{1, :};
S = net.reach(Star(lb, ub), struct('reachMethod', 'exact-star'));
for i = 1:40
    y = net.evaluate(lb + rand(2, 1) .* (ub - lb));
    inside = false;
    for k = 1:numel(S)
        if soundness_test_utils.verify_star_containment(S(k), y)
            inside = true; break
        end
    end
    assert(inside, 'exact-star misses an attained output');
end

function L = randomLayer(nOut, nIn, order, base)
    G = 4; step = 2 / G;
    grid = repmat(-1 + step * (-order:G + order), nIn, 1);
    grid = grid + 0.1 * step * (rand(size(grid)) - 0.5);      % not uniform
    coef = randn(nOut, nIn, G + order);
    if base
        L = KANLayer(coef, grid, order, randn(nOut, nIn));
    else
        L = KANLayer(coef, grid, order);
    end
end
