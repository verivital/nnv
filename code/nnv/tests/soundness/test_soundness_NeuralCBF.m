% Soundness tests for neural CBF verification
% NNEnclosure must contain sampled values, gradients and directional derivatives,
% and no verdict of NeuralCBF may contradict dense sampling.

rng(3);

%% Test 1: Values and gradients of every supported layer
kinds = {'relu', 'leaky', 'tanh', 'sigmoid', 'silu', 'kan1', 'kan3', 'relu-kan1'};
for k = 1:numel(kinds)
    net = randomNet(kinds{k});
    E = NNEnclosure(net);
    for width = [0.02 0.3 1.5]
        lb = 2 * rand(2, 1) - 1.5; ub = lb + width;
        V = randn(2, 2);
        B = E.bounds(lb, ub, V);
        X = lb + rand(2, 200) .* (ub - lb);
        [y, J] = E.valueAndJacobian(X);
        assert(abs(y(1) - net.evaluate(X(:, 1))) < 1e-10, '%s: value', kinds{k});
        assert(all(y >= B.lb & y <= B.ub), '%s: value bound is unsound', kinds{k});
        for i = 1:200
            assert(all(J(1, :, i) >= B.jacLb - 1e-10 & J(1, :, i) <= B.jacUb + 1e-10), ...
                '%s: gradient bound is unsound', kinds{k});
            d = J(1, :, i) * V;
            assert(all(d >= B.dirLb - 1e-10 & d <= B.dirUb + 1e-10), ...
                '%s: directional bound is unsound', kinds{k});
        end
    end
end

%% Test 2: Jacobians agree with finite differences
kinds = {'tanh', 'sigmoid', 'silu', 'kan3'};
for k = 1:numel(kinds)
    E = NNEnclosure(randomNet(kinds{k}));
    x = [0.13; -0.41]; e = 1e-6;
    [~, J] = E.valueAndJacobian(x);
    for j = 1:2
        d = zeros(2, 1); d(j) = e;
        slope = (E.valueAndJacobian(x + d) - E.valueAndJacobian(x - d)) / (2 * e);
        assert(abs(slope - J(1, j)) < 1e-5 * (1 + abs(slope)), '%s: Jacobian', kinds{k});
    end
end

%% Test 3: Verdicts against dense sampling
% Random barriers around a quadratic one, for a damped pendulum-like system.
kinds = {'relu', 'tanh', 'kan1', 'kan3'};
f = @(x) [x(2); -sin(x(1)) - x(2)];
b = 1.2; [A, C] = meshgrid(linspace(-b, b, 101)); X = [A(:)'; C(:)'];
for k = 1:numel(kinds)
    for t = 1:2
        net = barrierNet(kinds{k}, 0.05 * t);
        cbf = NeuralCBF(net, f, Box([-b; -b], [b; b]));
        r = cbf.verify(struct('conditions', {{'derivative'}}, 'maxBoxes', 400, 'samples', 100));
        [y, J] = NNEnclosure(net).valueAndJacobian(X);
        slack = squeeze(J(1, 1, :))' .* X(2, :) ...
            + squeeze(J(1, 2, :))' .* (-sin(X(1, :)) - X(2, :)) + y;
        worst = min([slack(y >= 0) inf]);
        if r.result == 1
            assert(worst >= -1e-9, '%s verified, but the slack reaches %g', kinds{k}, worst);
        elseif r.result == 0
            x = r.conditions.derivative.counterexample;
            [h, g] = NNEnclosure(net).valueAndJacobian(x);
            assert(h >= 0 && g * f(x) + h < 0, '%s: wrong counterexample', kinds{k});
        end
    end
end

%% Test 4: Linear bounds of every supported layer
kinds = {'relu', 'leaky', 'tanh', 'sigmoid', 'silu', 'kan1', 'kan3', 'relu-kan1'};
Q = [1 0; -1 0; 0 1; 0 -1; 0.5 1];
for k = 1:numel(kinds)
    E = NNEnclosure(randomNet(kinds{k}));
    for width = [0 0.02 0.3 1.5]
        lb = 2 * rand(2, 1) - 1.5; ub = lb + width; c = 0.5 * (lb + ub);
        v = randn(2, 1);
        [p, q] = E.linearBounds(lb, ub, v, Q);
        X = [lb + rand(2, 200) .* (ub - lb), lb, ub];
        [y, J] = E.valueAndJacobian(X);
        for i = 1:size(X, 2)
            t = Q(:, 1) * y(i) + Q(:, 2) * (J(1, :, i) * v);
            assert(all(t >= p * (X(:, i) - c) + q - 1e-10), ...
                '%s: linear bound is unsound', kinds{k});
        end
    end
end

function net = randomNet(kind)
    in = FullyConnectedLayer(randn(4, 2), randn(4, 1));
    out = FullyConnectedLayer(randn(1, 4), randn(1, 1));
    switch kind
        case 'relu',      net = NN({in, ReluLayer('a'), out});
        case 'leaky',     net = NN({in, LeakyReluLayer('a', 1, {'in'}, 1, {'out'}, 0.1), out});
        case 'tanh',      net = NN({in, TanhLayer('a'), out});
        case 'sigmoid',   net = NN({in, SigmoidLayer('a'), out});
        case 'silu',      net = NN({in, SiLULayer('a'), out});
        case 'kan1',      net = NN({randomKAN(3, 2, 1), randomKAN(1, 3, 1)});
        case 'kan3',      net = NN({randomKAN(3, 2, 3), randomKAN(1, 3, 3)});
        case 'relu-kan1', net = NN({in, ReluLayer('a'), randomKAN(1, 4, 1)});
    end
end

function L = randomKAN(nOut, nIn, order)
    G = 4; step = 2 / G;
    grid = repmat(-1 + step * (-order:G + order), nIn, 1);
    if order == 1
        L = KANLayer(randn(nOut, nIn, G + order), grid, order);
    else
        L = KANLayer(randn(nOut, nIn, G + order), grid, order, randn(nOut, nIn));
    end
end

function net = barrierNet(kind, noise)
    % About 0.6 - |x|^2, by least squares on random features or splines.
    [A, B] = meshgrid(linspace(-1.2, 1.2, 25)); X = [A(:)'; B(:)'];
    y = 0.6 - sum(X.^2, 1);
    if strncmp(kind, 'kan', 3)
        order = str2double(kind(4)); G = 6; step = 2.4 / G;
        grid = repmat(-1.2 + step * (-order:G + order), 2, 1);
        n = G + order; F = zeros(2 * n, size(X, 2));
        for j = 1:2 * n
            c = zeros(1, 2 * n); c(j) = 1;
            F(j, :) = KANLayer(permute(reshape(c, n, 2), [3 2 1]), grid, order).evaluate(X);
        end
        w = y * pinv(F);
        c = permute(reshape(w, n, 2), [3 2 1]);
        net = NN({KANLayer(c + noise * randn(size(c)), grid, order)});
    else
        W = 1.5 * randn(24, 2); b = 1.5 * randn(24, 1);
        if strcmp(kind, 'relu')
            act = ReluLayer('a'); F = max(W * X + b, 0);
        else
            act = TanhLayer('a'); F = tanh(W * X + b);
        end
        F = [F; ones(1, size(X, 2))];
        w = y * F' / (F * F' + 1e-4 * eye(25));
        net = NN({FullyConnectedLayer(W, b), act, ...
                  FullyConnectedLayer(w(1:24) .* (1 + noise * randn(1, 24)), w(25))});
    end
end
