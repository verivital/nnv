% test_clopper_pearson
% Clopper-Pearson probabilistic verification: bound, property and reach set.
% To run: results = runtests('test_clopper_pearson')

%% Test 1: upper limit solves the binomial tail equation
for c = {[0 30 1e-2], [3 30 1e-2], [12 60 1e-3], [29 30 1e-1]}
    k = c{1}(1); n = c{1}(2); beta = c{1}(3);
    p = clopper_pearson_upper(k, n, beta);
    i = 0:k;
    logc = gammaln(n+1) - gammaln(i+1) - gammaln(n-i+1);
    tail = sum(exp(logc + i*log(p) + (n-i)*log1p(-p)));
    assert(abs(tail/beta - 1) < 1e-6, 'tail probability must equal beta');
end

%% Test 2: published values
expected = [0.01372 0.02516 0.04357 0.06384];   % N = 1000, beta = 1e-6
got = clopper_pearson_upper([0 5 16 30], 1000, 1e-6);
assert(all(abs(got - expected) < 6e-6));
assert(clopper_pearson_upper(20, 1000, 1e-6) <= 0.05);
assert(clopper_pearson_upper(21, 1000, 1e-6) > 0.05);

%% Test 3: closed form at zero violations, one at N violations, monotone
assert(abs(clopper_pearson_upper(0, 500, 1e-3) - (1 - 1e-3^(1/500))) < 1e-12);
assert(clopper_pearson_upper(500, 500, 1e-3) == 1);
assert(all(diff(clopper_pearson_upper(0:500, 500, 1e-3)) > 0));

%% Test 4: invalid arguments are rejected
bad = {{-1, 10, 0.1}, {11, 10, 0.1}, {1.5, 10, 0.1}, {0, 0, 0.1}, {0, 10, 0}, {0, 10, 1}};
for i = 1:numel(bad)
    failed = false;
    try
        clopper_pearson_upper(bad{i}{:});
    catch
        failed = true;
    end
    assert(failed, 'case %d should be rejected', i);
end

%% Test 5: property of a function handle, HalfSpace specification
opts = struct('numSamples', 1000, 'seed', 0);
X = Star([0; 0], [1; 1]);
unsafe = HalfSpace([-1 0], -0.98);               % y1 >= 0.98
cert = verify_clopper_pearson(@(x) x, X, unsafe, opts);
assert(cert.violations > 0 && cert.violations < 60);
assert(cert.bound == clopper_pearson_upper(cert.violations, 1000, 1e-6));
assert(cert.counterexample(1) >= 0.98);
assert(cert.certified == (cert.bound <= 0.05));
safe = verify_clopper_pearson(@(x) x, X, HalfSpace([-1 0], -2), opts);
assert(safe.violations == 0 && safe.certified && isempty(safe.counterexample));

%% Test 6: an array of half-spaces is a union
opts = struct('numSamples', 2000, 'seed', 1);
X = Star(0, 1);
low = HalfSpace(1, 0.1); high = HalfSpace(-1, -0.9);
a = verify_clopper_pearson(@(x) x, X, low, opts);
b = verify_clopper_pearson(@(x) x, X, high, opts);
c = verify_clopper_pearson(@(x) x, X, [low high], opts);
assert(c.violations == a.violations + b.violations);

%% Test 7: function-handle specification and sampler
opts = struct('numSamples', 500, 'seed', 2);
cert = verify_clopper_pearson(@(x) 2*x, @() 0.3 + 0.1*randn(3, 1), @(y) y(1) > 0.6, opts);
assert(abs(cert.violations/500 - 0.5) < 0.1);
assert(~cert.certified);

%% Test 8: the seed reproduces and leaves the global generator alone
opts = struct('numSamples', 200, 'seed', 3);
rng(7); before = rand; rng(7);
a = verify_clopper_pearson(@(x) x, Star(0, 1), @(y) y > 0.5, opts);
after = rand;
b = verify_clopper_pearson(@(x) x, Star(0, 1), @(y) y > 0.5, opts);
assert(a.violations == b.violations && before == after);

%% Test 9: network on an ImageStar, robustness of a label
rng(0);
flat = FlattenLayer('flat'); flat.Type = 'nnet.cnn.layer.FlattenLayer';
net = NN({flat, ...
    FullyConnectedLayer([1 1 1 1; -1 0 0 0], [0; 0])}, [], 4, 2);
IM = 0.5*ones(2, 2);
X = ImageStar(single(IM - 0.1), single(IM + 0.1));
cert = verify_clopper_pearson(net, X, @(y) y(2) >= y(1), struct('numSamples', 100, 'seed', 0));
assert(cert.violations == 0);
assert(abs(cert.bound - (1 - 1e-6^(1/100))) < 1e-9);

%% Test 10: reach set and its certificate
rng(0);
W = {randn(8, 2), randn(2, 8)};
net = @(x) W{2}*max(W{1}*x, 0);
[R, cert] = reach_clopper_pearson(net, Star([-1; -1], [1; 1]), struct('numSamples', 2000, 'seed', 0));
assert(isa(R, 'Star') && R.dim == 2);
assert(cert.bound == clopper_pearson_upper(cert.violations, 2000, 1e-6));
assert(abs(cert.coverage - (1 - cert.bound)) < 1e-15);
B = R.getBox; lb = B.lb; ub = B.ub;
x = 2*rand(2, 20000) - 1;
y = net(x);
inside = mean(all(y >= lb & y <= ub, 1));
assert(inside >= cert.coverage, 'measured %.4f below certified %.4f', inside, cert.coverage);
wide = reach_clopper_pearson(net, Star([-1; -1], [1; 1]), struct('numSamples', 2000, 'seed', 0, 'margin', 0.1));
W2 = wide.getBox;
assert(all(W2.lb < lb) && all(W2.ub > ub));

%% Test 11: a given candidate set that contains nothing is rejected
failed = false;
try
    reach_clopper_pearson(@(x) x, Star(0, 1), struct('numSamples', 50, 'candidate', Star(5, 6)));
catch err
    failed = ~isempty(strfind(err.message, 'nothing to certify'));
end
assert(failed);

%% Test 12: the bound holds at the stated confidence
rng(0);
v = 0.03; n = 200; beta = 0.1;
k = sum(rand(n, 5000) < v, 1);
table = clopper_pearson_upper(0:n, n, beta);
assert(mean(table(k + 1) < v) <= beta);

%% Test 13: undefined outputs count as violations
nanHalf = @(x) x*(x > 0.5)/(x > 0.5);
opts = struct('numSamples', 400, 'seed', 0);
a = verify_clopper_pearson(nanHalf, Star(0, 1), HalfSpace(1, -1), opts);
b = verify_clopper_pearson(nanHalf, Star(0, 1), @(y) y < -1, opts);
assert(a.violations > 150 && b.violations == a.violations);
opts.candidate = Star(0, 1);
[~, c] = reach_clopper_pearson(nanHalf, Star(0, 1), opts);
assert(c.violations > 150);

%% Test 14: a property returns one value per output
refused = false;
try
    verify_clopper_pearson(@(x) x, Star([0; 0], [1; 1]), @(y) y > 0.5);
catch err
    refused = ~isempty(strfind(err.message, 'one true or false'));
end
assert(refused);

%% Test 15: a box is not certified with the draws that built it
beta = 0.1; failures = [0 0];
for seed = 1:40
    opts = struct('numSamples', 40, 'trainingSamples', 40, 'beta', beta, 'seed', seed);
    R = reach_clopper_pearson(@(x) x, Star([0; 0], [1; 1]), opts);
    B = R.getBox; lb = B.lb; ub = B.ub;
    risk = 1 - prod(ub - lb);
    v = verify_clopper_pearson(@(x) x, Star([0; 0], [1; 1]), @(y) any(y < lb | y > ub), opts);
    opts.candidate = B;
    [~, c] = reach_clopper_pearson(@(x) x, Star([0; 0], [1; 1]), opts);
    failures = failures + [risk > v.bound, risk > c.bound];
end
assert(all(failures <= 12));

%% Test 16: the printed bound is not below the bound
for p = [0.013719 1.38e-5 1.38e-8 0.5]
    printed = str2double(prob_percent(p))/100;
    assert(printed >= p && printed <= 1.1*p);
end
