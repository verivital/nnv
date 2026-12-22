% test_scenario
% Scenario-approach probabilistic verification: bound, property and reach set.
% To run: results = runtests('test_scenario')

%% Test 1: the bound solves the scenario equation
for c = {[0 30 1e-2], [3 30 1e-2], [12 60 1e-3], [28 30 1e-1]}
    k = c{1}(1); n = c{1}(2); beta = c{1}(3);
    t = 1 - scenario_upper(k, n, beta);
    i = k:n-1;
    lhs = beta/n*sum(exp(gammaln(i+1) - gammaln(k+1) - gammaln(i-k+1) + (i-k)*log(t)));
    rhs = exp(gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1) + (n-k)*log(t));
    assert(abs(lhs/rhs - 1) < 1e-6);
end

%% Test 2: published values
expected = [0.01648 0.02893 0.04863 0.05025 0.07005];   % N = 1000, beta = 1e-6
got = scenario_upper([0 5 16 17 30], 1000, 1e-6);
assert(all(abs(got - expected) < 6e-6));

%% Test 3: at least Clopper-Pearson, monotone, one at k = N
s = scenario_upper(0:200, 200, 1e-6);
assert(all(s >= clopper_pearson_upper(0:200, 200, 1e-6) - 1e-12));
assert(all(diff(s) > 0) && s(end) == 1);

%% Test 4: invalid arguments are rejected
bad = {{-1, 10, 0.1}, {11, 10, 0.1}, {1.5, 10, 0.1}, {0, 10, 0}};
for i = 1:numel(bad)
    failed = false;
    try
        scenario_upper(bad{i}{:});
    catch
        failed = true;
    end
    assert(failed, 'case %d should be rejected', i);
end

%% Test 5: property around one input
opts = struct('numSamples', 1000, 'seed', 0);
X = Star([0; 0], [1; 1]);
a = verify_scenario(@(x) x, X, HalfSpace([-1 0], -0.98), opts);
b = verify_clopper_pearson(@(x) x, X, HalfSpace([-1 0], -0.98), opts);
assert(a.violations == b.violations && a.violations > 0);
assert(a.bound == scenario_upper(a.violations, 1000, 1e-6) && a.bound > b.bound);

%% Test 6: reach set rests on one draw per face
[R, cert] = reach_scenario(@(x) x, Star([-1; -1], [1; 1]), struct('numSamples', 2000, 'seed', 0));
assert(isa(R, 'Star') && R.dim == 2);
assert(cert.support == 4);
assert(cert.bound == scenario_upper(4, 2000, 1e-6));
assert(cert.coverage == 1 - cert.bound && cert.confidence == 1 - 1e-6);

%% Test 7: a draw on several faces counts once
[~, cert] = reach_scenario(@(x) [x(1); x(1); x(1)], Star([-1; -1], [1; 1]), ...
    struct('numSamples', 300, 'seed', 0));
assert(cert.support == 2);
[~, cert] = reach_scenario(@(x) [2; 2], Star([-1; -1], [1; 1]), struct('numSamples', 300));
assert(cert.support == 1);

%% Test 8: too few samples for the number of outputs
failed = false;
try
    reach_scenario(@(x) randn(200, 1), Star(0, 1), struct('numSamples', 20, 'seed', 0));
catch err
    failed = ~isempty(strfind(err.message, 'nothing to certify'));
end
assert(failed);

%% Test 9: the reach-set guarantee holds at the stated confidence
% Uniform outputs: the mass outside the box is known exactly.
bad = 0;
for seed = 1:100
    [R, cert] = reach_scenario(@(x) x, Star(0, 1), struct('numSamples', 60, 'beta', 0.1, 'seed', seed));
    B = R.getBox;
    bad = bad + (1 - (B.ub - B.lb) > cert.bound);
end
assert(bad <= 10);

%% Test 10: a box needs finite outputs
refused = false;
try
    reach_scenario(@(x) x*(x > 0.5)/(x > 0.5), Star(0, 1), struct('numSamples', 200, 'seed', 0));
catch err
    refused = ~isempty(strfind(err.message, 'finite'));
end
assert(refused);

%% Test 11: a box is not certified with the draws that built it
beta = 0.1; failures = 0;
for seed = 1:40
    opts = struct('numSamples', 40, 'beta', beta, 'seed', seed);
    opts.candidate = getBox(reach_scenario(@(x) x, Star([0; 0], [1; 1]), opts));
    risk = 1 - prod(opts.candidate.ub - opts.candidate.lb);
    [~, c] = reach_clopper_pearson(@(x) x, Star([0; 0], [1; 1]), opts);
    failures = failures + (risk > c.bound);
end
assert(failures <= 12);
