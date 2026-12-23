% Tests for NeuralCBF
% Barriers with known answers.
%
% Disc barrier: h = 1 - |x1| - |x2|, a ReLU network, safe inside the diamond.

W = [1 0; -1 0; 0 1; 0 -1];
diamond = NN({FullyConnectedLayer(W, zeros(4, 1)), ReluLayer('relu'), ...
              FullyConnectedLayer(-ones(1, 4), 1)});
domain = Box([-1.5; -1.5], [1.5; 1.5]);
stable = @(x, u) [-x(1) + u(1); -x(2) + u(2)];
nets = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN', 'networks');

%% Test 1: A correct barrier is verified
cbf = NeuralCBF(diamond, @(x) [-x(1); -x(2)], domain);
cbf.Initial = Box([-0.2; -0.2], [0.2; 0.2]);
cbf.Unsafe = {Box([1.2; -1.5], [1.5; 1.5]), HalfSpace([1 0], -1.2)};
r = cbf.verify();
assert(r.result == 1, r.summary);
assert(isequal(fieldnames(r.conditions), {'initial'; 'unsafe'; 'derivative'; 'containment'}));

%% Test 2: Sign conditions are refuted with a counterexample
cbf = NeuralCBF(diamond, @(x) [-x(1); -x(2)], domain);
cbf.Initial = Box([-0.9; -0.9], [0.9; 0.9]);     % sticks out of the diamond
cbf.Unsafe = Box([0.5; -0.1], [1.5; 0.1]);       % overlaps it
r = cbf.verify();
assert(r.result == 0 && r.conditions.initial.result == 0 && r.conditions.unsafe.result == 0);
x = r.conditions.initial.counterexample;
assert(all(abs(x) <= 0.9) && diamond.evaluate(x) < 0);
x = r.conditions.unsafe.counterexample;
assert(x(1) >= 0.5 && diamond.evaluate(x) >= 0);

%% Test 3: An unstable system violates the derivative condition
cbf = NeuralCBF(diamond, @(x) [x(1); x(2)], domain);
r = cbf.verify();
assert(r.conditions.derivative.result == 0);
x = r.conditions.derivative.counterexample;
% dh/dt + h = 1 - 2 (|x1| + |x2|) for this system
assert(1 - 2 * sum(abs(x)) < 0 && diamond.evaluate(x) >= 0);

%% Test 4: Containment catches a safe set that leaves the domain
cbf = NeuralCBF(diamond, @(x) [-x(1); -x(2)], Box([-0.5; -0.5], [0.5; 0.5]));
r = cbf.verify();
assert(r.conditions.containment.result == 0 && r.conditions.derivative.result == 1);

%% Test 5: Best admissible input
% x' = x + u needs |u| up to 1 to hold the diamond, alpha = 1 asks for a bit less.
f = @(x, u) [x(1) + u(1); x(2) + u(2)];
cbf = NeuralCBF(diamond, f, domain);
cbf.InputSet = Box([-1.5; -1.5], [1.5; 1.5]);
r = cbf.verify();
assert(r.result == 1, r.summary);
cbf.InputSet = Box([-0.3; -0.3], [0.3; 0.3]);
r = cbf.verify();
assert(r.conditions.derivative.result == 0);

%% Test 6: Controller in the loop, and its input limits
f = @(x, u) [x(1) + u(1); x(2) + u(2)];
cbf = NeuralCBF(diamond, f, domain);
cbf.Controller = NN({FullyConnectedLayer(-2 * eye(2), [0; 0])});
cbf.InputSet = Box([-3; -3], [3; 3]);
r = cbf.verify();
assert(r.result == 1, r.summary);
cbf.Controller = @(x) [-2 * x(1); -2 * x(2)];    % the same as a function
r = cbf.verify();
assert(r.result == 1, r.summary);
cbf.InputSet = Box([-1; -1], [1; 1]);            % u = -2 x leaves this box
r = cbf.verify();
assert(r.conditions.input.result == 0);

%% Test 7: A NonLinearODE plant can be passed directly
plant = struct('dynamics_func', @(x, u) [-x(1); -x(2)], 'nI', 0);
r = NeuralCBF(diamond, plant, domain).verify();
assert(r.result == 1, r.summary);

%% Test 8: Barrier certificate and flipped sign convention
flipped = NN({FullyConnectedLayer(W, zeros(4, 1)), ReluLayer('relu'), ...
              FullyConnectedLayer(ones(1, 4), -1)});
cbf = NeuralCBF(flipped, @(x) [-x(1); -x(2)], domain);
cbf.SafeWhen = 'nonpositive';
cbf.Alpha = [];
cbf.Initial = Box([-0.2; -0.2], [0.2; 0.2]);
cbf.Unsafe = Box([1.2; -1.5], [1.5; 1.5]);
r = cbf.verify();
assert(r.result == 1, r.summary);

%% Test 9: Oblique kinks
% The kink of |x1 - x2| passes through every small box on the diagonal, where
% bounding the gradient component by component never decides the condition.
ridge = NN({FullyConnectedLayer([1 -1; -1 1; 1 1; -1 -1], zeros(4, 1)), ...
            ReluLayer('relu'), FullyConnectedLayer(-ones(1, 4), 1)});
cbf = NeuralCBF(ridge, @(x) [-2 * x(1) + x(2); -x(1) - 2 * x(2)], domain);
r = cbf.verify(struct('conditions', {{'derivative'}}, 'maxBoxes', 3000));
assert(r.result == 1, r.summary);

%% Test 10: Budget and timeout end in unknown
cbf = NeuralCBF(diamond, @(x) [-x(1); -x(2)], domain);
r = cbf.verify(struct('maxBoxes', 1));
assert(r.result == 2 && r.conditions.derivative.result == 2);
assert(~isempty(strfind(r.conditions.derivative.reason, 'maxBoxes')));

%% Test 11: Mistakes are reported
assertFails(@() NeuralCBF(NN({FullyConnectedLayer(eye(2), [0; 0])}), stable, domain).verify());
cbf = NeuralCBF(diamond, stable, domain);        % inputs, but neither set nor controller
assertFails(@() cbf.verify());
cbf = NeuralCBF(diamond, @(x, u) [u(1)^2; -x(2)], domain);
cbf.InputSet = Box(-1, 1);                       % not control-affine
assertFails(@() cbf.verify());
cbf = NeuralCBF(diamond, @(x) [-x(1); -x(2)], domain);
cbf.Unsafe = Box([3; 3], [4; 4]);                % outside the domain
assertFails(@() cbf.verify());
cbf = NeuralCBF(NN({SoftmaxLayer('s')}), @(x) [-x(1); -x(2)], domain);
assertFails(@() cbf.verify());

%% Test 12: The KAN pendulum of the KAN verification paper
% The barrier uses "B <= 0 is safe". The piecewise-linear one satisfies the sign
% conditions, but not the derivative condition.
b = pi / 4;
cbf = NeuralCBF(load_KAN_from_mat(fullfile(nets, 'pendulum_barrier_pwl.mat'), true), ...
    @(x, u) [x(2); 9.8 * sin(x(1)) + u(1)], Box([-b; -b], [b; b]));
cbf.Controller = load_KAN_from_mat(fullfile(nets, 'pendulum_controller_pwl.mat'), true);
cbf.Initial = Box([-0.15; -0.15], [0.15; 0.15]);
cbf.Unsafe = Box([0.7; -b], [b; b]);
cbf.SafeWhen = 'nonpositive';
cbf.Alpha = [];
r = cbf.verify(struct('conditions', {{'initial', 'unsafe', 'derivative'}}));
assert(r.conditions.initial.result == 1 && r.conditions.unsafe.result == 1, r.summary);
assert(r.conditions.derivative.result == 0, r.summary);

%% Test 13: Functions without interval bounds are refused
% norm of a CORA interval is a number, the largest norm in the box. The disc would
% shrink to the boxes that lie inside it, and h = 0.33 - x1 looks safe.
c = [0.53; 0.41];
h = NN({FullyConnectedLayer([-1 0], 0.33)});
cbf = NeuralCBF(h, @(x) -x, Box([-1; -1], [1; 1]));
cbf.Unsafe = @(x) sqrt((x(1) - c(1))^2 + (x(2) - c(2))^2) - 0.3;
opt = struct('conditions', {{'unsafe'}}, 'samples', 0);
assert(cbf.verify(opt).result == 0);
cbf.Unsafe = @(x) norm(x - c) - 0.3;
assertFails(@() cbf.verify(opt));
cbf = NeuralCBF(h, @(x) [0.9 - norm(x); -x(2)], Box([-1; -1], [1; 1]));
assertFails(@() cbf.verify(struct('conditions', {{'derivative'}})));
% constant components are numbers and exact
cbf = NeuralCBF(h, @(x) [-1; -x(2)], Box([-1; -1], [1; 1]));
assert(cbf.verify(struct('conditions', {{'derivative'}})).result == 1);

%% Test 14: No counterexample from the slope at a kink
% h = x1 - x2 + 0.1 written with ReLUs, dh/dt = 0.5 + 4*x2^2 > 0. With slope 0 for
% every ReLU at the origin, the derivative there would come out negative.
h = NN({FullyConnectedLayer([1 0; -1 0; 0 1], [0; 0; 5]), ReluLayer('relu'), ...
        FullyConnectedLayer([1 -1 -1], 5.1)});
cbf = NeuralCBF(h, @(x) [2 + 4*x(2)^2; 1.5], Box([-1; -1], [1; 1]));
for alpha = {1, []}
    cbf.Alpha = alpha{1};
    r = cbf.verify(struct('conditions', {{'derivative'}}, 'maxBoxes', 300));
    assert(r.result ~= 0, r.summary);
end

%% Test 15: One input has to work on both sides of a kink
% x2 falls at rate 5 for every input, from the initial into the unsafe set. The kinks
% of h = 1 - 10*|x1| - |x2| lie on the edges of the boxes.
C = zeros(1, 2, 3); C(1, 1, :) = [-15 0 -15]; C(1, 2, :) = [-0.5 1 -0.5];
kan = NN({KANLayer('k', C, repmat([-3 -1.5 0 1.5 3], 2, 1), 1)});
relu = NN({FullyConnectedLayer([1 0; -1 0; 0 1; 0 -1], zeros(4, 1)), ReluLayer('relu'), ...
           FullyConnectedLayer([-10 -10 -1 -1], 1)});
nets = {kan, relu};
for i = 1:2
    cbf = NeuralCBF(nets{i}, @(x, u) [u(1); -5 + 0*x(1)], Box([-1.5; -1.5], [1.5; 1.5]));
    cbf.InputSet = Box(-1, 1);
    for bounds = {'linear', 'interval'}
        r = cbf.verify(struct('conditions', {{'derivative'}}, 'maxBoxes', 300, ...
            'bounds', bounds{1}));
        assert(r.result ~= 1, r.summary);
    end
    % a stable plant that hardly uses its input
    cbf = NeuralCBF(nets{i}, @(x, u) [-x(1) + u(1); -x(2)], Box([-1.5; -1.5], [1.5; 1.5]));
    cbf.InputSet = Box(-1e-3, 1e-3);
    r = cbf.verify(struct('conditions', {{'derivative'}}, 'maxBoxes', 5000));
    assert(r.result == 1, r.summary);
end

%% Test 16: Weights that are not finite are refused
% max(NaN, 0) = 0 would hide the NaN behind a ReLU
h = NN({FullyConnectedLayer([NaN 0; 0 1], [0; 0]), ReluLayer('relu'), ...
        FullyConnectedLayer([1 1], 1)});
cbf = NeuralCBF(h, @(x) -x, Box([-1; -1], [1; 1]));
assertFails(@() cbf.verify());

%% Test 17: Alpha must not be positive at 0
% With x' = -1 every trajectory leaves the set where tanh(x) >= 0
h = NN({FullyConnectedLayer(1, 0), TanhLayer()});
cbf = NeuralCBF(h, @(x) -1 + 0*x(1), Box(-1, 1));
opt = struct('conditions', {{'derivative'}});
for alpha = {@(h) h + 2, @(h) NaN*h}
    cbf.Alpha = alpha{1};
    assertFails(@() cbf.verify(opt));
end
for alpha = {1, @(h) h, @(h) h^3, @(h) h - 0.1}      % the last one asks for more
    cbf.Alpha = alpha{1};
    assert(cbf.verify(opt).result == 0);
end

%% Test 18: A region given as a function must meet the domain
% Otherwise every box would be dismissed, and the condition would count as verified
h = NN({FullyConnectedLayer(1, 0), TanhLayer()});
cbf = NeuralCBF(h, @(x) -x(1), Box(-1, 1));
outside = @(x) 100 - x(1)^2;
cbf.Unsafe = outside;
assertFails(@() cbf.verify(struct('conditions', {{'unsafe'}})));
cbf.Unsafe = {@(x) x(1) + 0.5, outside};
assertFails(@() cbf.verify(struct('conditions', {{'unsafe'}})));
cbf.Initial = outside;
assertFails(@() cbf.verify(struct('conditions', {{'initial'}})));
% regions that random states miss are accepted, and checked
for r = {@(x) (x(1) + 0.7)^2 - 1e-14, @(x) x(1) + 1}
    cbf.Unsafe = r{1};
    assert(cbf.verify(struct('conditions', {{'unsafe'}})).result == 1);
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
