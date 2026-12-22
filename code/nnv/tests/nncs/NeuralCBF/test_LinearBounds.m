% Tests for the linear bounds of NeuralCBF: one linear function of the state
% bounds the barrier, its derivative along the flow, or a sum of both.

rng(0);
dense = @(q, p) FullyConnectedLayer(randn(q, p), randn(q, 1));
nets = {NN({dense(6, 2), TanhLayer('a'), dense(5, 6), TanhLayer('b'), dense(1, 5)}), ...
        NN({dense(6, 2), SiLULayer(), dense(5, 6), SigmoidLayer('b'), dense(1, 5)}), ...
        NN({dense(6, 2), ReluLayer('a'), dense(5, 6), ReluLayer('b'), dense(1, 5)})};
folder = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN', 'networks');
kans = {'pendulum_barrier_cubic.mat', 'pendulum_barrier_pwl.mat'};
Q = [1 0; -1 0; 0 1; 0 -1; 0.7 1];

%% Test 1: the lines hold at sampled states, for smooth and ReLU networks
for i = 1:numel(nets)
    checkLines(nets{i}, Q, 1);
end

%% Test 2: the lines hold at sampled states, for KANs
for i = 1:numel(kans)
    checkLines(load_KAN_from_mat(fullfile(folder, kans{i}), true), Q, 0.4);
end

%% Test 3: the error is quadratic in the box
E = NNEnclosure(nets{1}); v = [1; -0.5]; gap = [0 0]; r = [0.02 0.01];
for k = 1:2
    for t = 1:10
        c = 2*rand(2, 1) - 1;
        [~, q] = E.linearBounds(c - r(k), c + r(k), v, [0 1]);
        [~, J] = E.valueAndJacobian(c);
        gap(k) = gap(k) + J*v - q;
    end
    rng(1);
end
rng(1);
assert(gap(2) > 0 && gap(2) < gap(1)/2);

%% Test 4: interval derivatives of the dynamics
fs = {@(x) [x(1)*x(2) - x(2)^3; 9.8*sin(x(1)) + x(2)], ...
      @(x) [cos(x(1))*exp(-x(2)); x(1)/(3 + x(2)^2)], ...
      @(x) [1 2; -0.5 1]*[x(2); tanh(x(1))] - x, ...
      @(x) [sqrt(4 + x(1)); 2*x(2) - (-x(1))]};
for i = 1:numel(fs)
    for t = 1:20
        c = 2*rand(2, 1) - 1; r = 0.2*rand(2, 1);
        y = fs{i}(DualInterval.variable(c - r, c + r));
        for s = 1:10
            x = c + (2*rand(2, 1) - 1).*r;
            for j = 1:2
                e = zeros(2, 1); e(j) = 1e-6;
                d = (fs{i}(x + e) - fs{i}(x - e))/2e-6;
                assert(all(d >= y.lo(:, j) - 1e-6) && all(d <= y.hi(:, j) + 1e-6));
            end
        end
    end
end

x = DualInterval.variable([-1; 0], [1; 2]);          % one value per expression
assert(isequal(size(x.lo), [2 2]) && isequal(size(x.lo, 1), 2) && length(x) == 2);
assert(isequal(size(x(1)), [1 1]) && isequal(size([x(end); 1]), [2 1]));

%% Test 5: minimum over a box with a linear constraint
for t = 1:30
    p = randn(1, 3); g = randn(1, 3); q = randn; k = randn; r = rand(3, 1);
    m = NeuralCBF.minimumOnBox(p, q, r, g, k);
    Y = (2*rand(3, 5000) - 1).*r;
    Y = Y(:, g*Y + k <= 0);
    assert(isempty(Y) || all(p*Y + q >= m - 1e-9));
end
% min y subject to y >= 0.5 on [-1, 1]
assert(abs(NeuralCBF.minimumOnBox(1, 0, 1, -1, 0.5) - 0.5) < 1e-9);
assert(NeuralCBF.minimumOnBox(1, 0, 1, -1, 2) == inf);

%% Test 6: same verdict with fewer boxes
cbf = NeuralCBF(pendulumBarrier(), @(x, u) [x(2); 9.8*sin(x(1)) + u(1)], ...
    Box([-0.8; -0.8], [0.8; 0.8]));
cbf.Controller = @(x) -20.0976*x(1) - 7.0849*x(2);
only = {{'derivative'}};
a = cbf.verify(struct('conditions', only));
b = cbf.verify(struct('conditions', only, 'bounds', 'interval'));
assert(a.result == 1 && b.result == 1);
assert(a.conditions.derivative.boxes < 0.8*b.conditions.derivative.boxes);

%% Test 7: dynamics without a derivative rule still work
cbf = NeuralCBF(pendulumBarrier(), @(x, u) [x(2) + 0*abs(x(1)); 9.8*sin(x(1)) + u(1)], ...
    Box([-0.8; -0.8], [0.8; 0.8]));
cbf.InputSet = Box(-14, 14);
r = cbf.verify(struct('conditions', {{'derivative'}}));
assert(r.result == 1, r.summary);

%% Test 8: unknown bounds are reported
cbf = NeuralCBF(pendulumBarrier(), @(x) -x, Box([-0.8; -0.8], [0.8; 0.8]));
failed = false;
try
    cbf.verify(struct('bounds', 'exact'));
catch
    failed = true;
end
assert(failed);

%% Test 9: a function of the state has the right derivatives or is refused
fs = {@(x) sum(x), @(x) sum(x, 1), @(x) sum(x, 2), @(x) x/numel(x), ...
      @(x) ones(1, numel(x))*x, @(x) isscalar(x)*x, @(x) size(x, 1)*x, ...
      @(x) x.*[1 2], @(x) x + [1 2], @(x) sum(x.*[1 2], 2), @(x) x.*[1; 2], ...
      @(x) x./[1 2], @(x) x(1)*[1 2], @(x) x'*x, @(x) norm(x), @(x) max(x, 0)};
known = [1 2 3 4 5 7 11];                            % these must not be refused
lb = [1; -0.6]; ub = [2; 0.4]; x = 0.5*(lb + ub);
for i = 1:numel(fs)
    try
        y = fs{i}(DualInterval.variable(lb, ub));
    catch
        assert(~ismember(i, known), func2str(fs{i}));
        continue
    end
    for j = 1:2
        e = zeros(2, 1); e(j) = 1e-6;
        d = (fs{i}(x + e) - fs{i}(x - e))/2e-6;
        assert(isequal(size(d), size(y.lo(:, j))), func2str(fs{i}));
        assert(all(d >= y.lo(:, j) - 1e-6 & d <= y.hi(:, j) + 1e-6), func2str(fs{i}));
    end
end

%% Test 10: a sum over the second dimension does not prove a false condition
% The dynamics are [-x(2); 0], so h = x(1) falls at rate 0.4 where x(2) = 0.4
cbf = NeuralCBF(NN({FullyConnectedLayer([1 0], 0)}), ...
    @(x) [-x(2); 0] + sum(x, 2) - x, Box([1; -0.6], [2; 0.4]));
cbf.Alpha = 0;
r = cbf.verify(struct('conditions', {{'derivative'}}, 'samples', 0, 'maxBoxes', 200));
assert(r.result ~= 1, r.summary);

%% Test 11: dynamics written with one assignment per component
fs = {@assignExisting, @assignGrowing, @assignZeros, @assignRange, @assignNumber, ...
      @(x) subsasgn(x, substruct('()', {2, 2}), x(1)), @(x) repmat(x(1), 2, 1), ...
      @(x) cat(1, x(1), x(2)), @(x) x', @(x) reshape(x, 1, 2)};
known = [1 4 5];                                     % these must not be refused
lb = [1; -0.6]; ub = [2; 0.4]; x = 0.5*(lb + ub);
for i = 1:numel(fs)
    try
        y = fs{i}(DualInterval.variable(lb, ub));
        lo = y.lo; hi = y.hi;                        % fails for an array of objects
    catch
        assert(~ismember(i, known), func2str(fs{i}));
        continue
    end
    for j = 1:2
        e = zeros(2, 1); e(j) = 1e-6;
        d = (fs{i}(x + e) - fs{i}(x - e))/2e-6;
        assert(isequal(size(d), size(lo(:, j))), func2str(fs{i}));
        assert(all(d >= lo(:, j) - 1e-6 & d <= hi(:, j) + 1e-6), func2str(fs{i}));
    end
end

%% Test 12: an assignment in the dynamics does not prove a false condition
% h = 3 + x2, and dh/dt + h = -0.02 at x = (1, 1)
cbf = NeuralCBF(NN({FullyConnectedLayer([0 1], 3)}), @assignExisting, Box([-1; -1], [1; 1]));
r = cbf.verify(struct('conditions', {{'derivative'}}, 'samples', 0, 'maxBoxes', 500));
assert(r.result ~= 1, r.summary);

function dx = assignExisting(x)
    dx = [0 1; 0 -1]*x;
    dx(2) = dx(2) - 2 - 0.51*(x(1)^2 + x(2)^2);
end

function dx = assignGrowing(x)
    dx(1, 1) = x(2);
    dx(2, 1) = x(1)*x(2) - 1;
end

function dx = assignZeros(x)
    dx = zeros(2, 1);
    dx(1) = x(2);
    dx(2) = x(1)*x(2) - 1;
end

function dx = assignRange(x)
    dx = 2*x;
    dx(1:2) = [x(2); x(1)^2];
end

function dx = assignNumber(x)
    dx = 2*x;
    dx(1) = 3;
end

function net = pendulumBarrier()
    folder = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NNCS', 'NeuralCBF');
    addpath(folder);
    net = load_barrier('pendulum_tanh');
end

function checkLines(net, Q, width)
    E = NNEnclosure(net);
    for t = 1:12
        c = (2*rand(2, 1) - 1)*0.7; r = width*rand(2, 1)*(1 + mod(t, 2)*9)/10;
        v = randn(2, 1);
        [p, q] = E.linearBounds(c - r, c + r, v, Q);
        assert(isequal(size(p), [size(Q, 1) 2]) && numel(q) == size(Q, 1));
        X = c + r.*[2*rand(2, 40) - 1, [1 1 -1 -1; 1 -1 1 -1]];
        [h, J] = E.valueAndJacobian(X);
        for i = 1:size(X, 2)
            true_ = Q(:, 1)*h(i) + Q(:, 2)*(J(:, :, i)*v);
            assert(all(p*(X(:, i) - c) + q <= true_ + 1e-9));
        end
    end
end
