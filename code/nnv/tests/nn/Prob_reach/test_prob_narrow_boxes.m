% test_prob_narrow_boxes
% The random inputs of the probabilistic methods are uniform over the input set. A
% box with few numbers of the precision of the network is refused: the network
% rounded all inputs to a few points there, and the certificate was misleading.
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
        struct('numSamples', 3000, 'seed', 0, 'precision', 'double'));
    assert(cert.bound >= rows(i,3));
    assert(abs(cert.violations/cert.samples - rows(i,3)) < 0.03);
end

%% Test 3: double precision has its own limit
failed = false;
try
    verify_clopper_pearson(@(x) x, Box(1000.1, 1000.1 + 1e-12), @(y) y <= 0, struct('precision', 'double'));
catch
    failed = true;
end
assert(failed);

%% Test 4: the inputs are uniform over the box and are not rounded
lb = [0.1; -0.7; 0]; ub = [0.3; -0.1; 1e-3];
draw = prob_sampler(@(x) single(x), Box(lb, ub));
X = zeros(3, 4000);
for i = 1:4000
    X(:, i) = draw();
end
assert(all(all(X >= lb & X <= ub)) && ~isequal(X, double(single(X))));
assert(all(abs(mean((X - lb)./(ub - lb), 2) - 0.5) < 0.03));
% bounds in single precision give inputs in single precision
x = feval(prob_sampler(@(x) x, Box(single(lb), single(ub))));
assert(isa(x, 'single') && all(x >= single(lb) & x <= single(ub)));

%% Test 5: a side that is a single point is accepted
draw = prob_sampler(@(x) single(x), Box([0.1; 0], [0.1; 1]));
x = draw();
assert(x(1) == 0.1);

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

%% Test 9: a function handle counts as single, whatever class it returns
X = Box(0.1, 0.1 + 1e-9);
net = @(x) double(single(x));                % computes in single, returns double
calls = {@() verify_clopper_pearson(net, X, @(y) y <= 0), ...
         @() verify_scenario(net, X, @(y) y <= 0), ...
         @() reach_clopper_pearson(net, X), ...
         @() reach_scenario(net, X)};
for j = 1:numel(calls)
    message = '';
    try
        calls{j}();
    catch e
        message = e.message;
    end
    % the message names the option for functions that do compute in double
    assert(~isempty(strfind(message, 'too narrow')) && ~isempty(strfind(message, '''precision''')), ...
        'method %d: %s', j, message); %#ok<STREMP>
end

%% Test 10: the option precision reaches every method
X = Box(0.1, 0.1 + 1e-9);
options = struct('numSamples', 200, 'seed', 0, 'precision', 'double');
cert = verify_scenario(@(x) x, X, @(y) y <= 0, options);
assert(cert.violations == 0);
R = reach_scenario(@(x) x, X, options);
assert(R.state_lb >= X.lb && R.state_ub <= X.ub && R.state_ub > R.state_lb);
R = reach_clopper_pearson(@(x) x, X, options);
assert(R.state_lb >= X.lb && R.state_ub <= X.ub && R.state_ub > R.state_lb);

%% Test 11: one layer in single precision is enough, whatever class the network returns
net = NN({FullyConnectedLayer(single(1), single(0)), FeatureInputLayer(1, 'none')});
assert(isa(net.evaluate(0.1), 'double'));    % FeatureInputLayer returns double
message = '';
try
    verify_clopper_pearson(net, Box(0.1, 0.1 + 1e-9), @(y) y <= 0);
catch e
    message = e.message;
end
assert(~isempty(strfind(message, 'too narrow')), message); %#ok<STREMP>

%% Test 12: a network in double precision needs no option
net = NN({FullyConnectedLayer(1, 0)});
cert = verify_clopper_pearson(net, Box(0.1, 0.1 + 1e-9), @(y) y <= 0.1 + 0.5e-9, struct('seed', 0));
assert(abs(cert.violations/cert.samples - 0.5) < 0.08);
net = NN({FullyConnectedLayer(single(1), single(0))});
net = net.changeParamsPrecision('double');
assert(strcmp(prob_precision(net, 0.1, 0.2), 'double'));

%% Test 13: a wrong precision is refused
bad = {{@(x) x, 'half'}, {NN({FullyConnectedLayer(single(1), single(0))}), 'double'}, ...
       {NN({FullyConnectedLayer(1, 0)}), 'single'}};
words = {'''single'' or ''double''', 'changeParamsPrecision', 'changeParamsPrecision'};
for i = 1:numel(bad)
    message = '';
    try
        verify_clopper_pearson(bad{i}{1}, Box(0, 1), @(y) y <= 0, struct('precision', bad{i}{2}));
    catch e
        message = e.message;
    end
    assert(~isempty(strfind(message, words{i})), 'case %d: %s', i, message); %#ok<STREMP>
end

%% Test 14: numbers in single precision are found wherever a layer keeps them
places = {struct('Layers', {{struct('W', single(1))}}), struct('Layers', {{struct('W', {{1, single(1)}})}}), ...
          struct('Layers', {{struct('M', containers.Map({'a'}, {single(1)}))}})};
for i = 1:numel(places)
    net = places{i};
    net.evaluate = @(x) double(x);
    assert(strcmp(prob_precision(net, 0.1, 0.2), 'single'), 'case %d', i);
end
net = struct('Layers', {{struct('W', 1, 'b', single([]), 'name', 'fc', 'M', containers.Map({'a'}, {1}))}}, 'evaluate', @(x) x);
assert(strcmp(prob_precision(net, 0.1, 0.2), 'double'));

%% Test 15: rounding in the network counts, also when it is rare on each side
% each of the 300 inputs is rounded below its lower bound with probability 1/4096
s = double(eps(single(1)));
lb = (1 + s/4)*ones(300, 1);
cert = verify_clopper_pearson(@(x) single(x), Box(lb, lb + 1024*s), @(y) any(y < lb), ...
    struct('numSamples', 3000, 'seed', 0));
rate = 1 - (1 - 1/4096)^300;                 % 7 percent
assert(abs(cert.violations/cert.samples - rate) < 0.02 && cert.bound >= rate);
