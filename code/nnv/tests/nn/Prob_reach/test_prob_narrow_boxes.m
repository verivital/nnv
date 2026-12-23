% test_prob_narrow_boxes
% The random inputs of the probabilistic methods lie in the input set and are
% spread over it, also when the network computes in single precision. On a box with
% few numbers of that precision, rounding used to move the inputs to a few points
% or out of the box, and the certificate was wrong.
% To run: results = runtests('test_prob_narrow_boxes')

%% Test 1: a single-precision network refuses boxes with few single numbers
boxes = [0.1 0.1+1e-9; 1000.1 1000.1+2e-5; 1000.1 1000.1+1e-4];
for i = 1:size(boxes, 1)
    X = Box(boxes(i,1), boxes(i,2));
    calls = {@() verify_clopper_pearson(@(x) single(x), X, @(y) y <= 0), ...
             @() verify_scenario(@(x) single(x), X, @(y) y <= 0), ...
             @() reach_clopper_pearson(@(x) single(x), X), ...
             @() reach_scenario(@(x) single(x), X)};
    for j = 1:numel(calls)
        message = '';
        try
            calls{j}();
        catch e
            message = e.message;
        end
        assert(~isempty(strfind(message, 'too narrow')), 'box %d, method %d', i, j); %#ok<STREMP>
        assert(~isempty(strfind(message, 'single')), 'box %d, method %d', i, j); %#ok<STREMP>
    end
end

%% Test 2: in double precision the bound covers the true rate
rows = [0.1 1e-9 0.999; 1000.1 2e-5 0.95; 1000.1 1e-4 0.09];   % lower end, width, true rate
for i = 1:size(rows, 1)
    lb = rows(i,1); ub = lb + rows(i,2); limit = lb + rows(i,3)*rows(i,2);
    cert = verify_clopper_pearson(@(x) x, Box(lb, ub), @(y) y <= limit, ...
        struct('numSamples', 3000, 'seed', 0));
    assert(cert.bound >= rows(i,3));
    assert(abs(cert.violations/cert.samples - rows(i,3)) < 0.03);
end

%% Test 3: double precision has its own limit
failed = false;
try
    verify_clopper_pearson(@(x) x, Box(1000.1, 1000.1 + 1e-12), @(y) y <= 0);
catch
    failed = true;
end
assert(failed);

%% Test 4: every input lies in the box and is a number of the network's precision
lb = [0.1; -0.7; 0]; ub = [0.3; -0.1; 1e-3];
draw = prob_sampler(@(x) single(x), Box(lb, ub));
for i = 1:2000
    x = draw();
    assert(all(x >= lb & x <= ub) && isequal(x, double(single(x))));
end

%% Test 5: a side that is a single point is accepted
draw = prob_sampler(@(x) single(x), Box([0.1; 0], [0.1; 1]));
x = draw();
assert(x(1) == double(single(0.1)));

%% Test 6: a network in single precision
net = @(x) single([1 -1; 2 0.5])*x + single([0.5; -1]);
cert = verify_clopper_pearson(net, Box([0; 0], [1; 1]), HalfSpace([1 0], -0.6), struct('seed', 0));
assert(cert.violations == 0);

%% Test 7: a function handle as input is used as it is
inputs = @() 0.25;
draw = prob_sampler(@(x) single(x), inputs);
assert(draw() == 0.25);

%% Test 8: the conformal method refuses a narrow box as well
net = NN({FullyConnectedLayer(single(1), single(0))});
message = '';
try
    Prob_reach(net, ImageStar(0.1, 0.1 + 1e-9), struct('coverage', 0.99, 'confidence', 0.99, 'train_device', 'cpu'));
catch e
    message = e.message;
end
assert(~isempty(strfind(message, 'too narrow')), message); %#ok<STREMP>
