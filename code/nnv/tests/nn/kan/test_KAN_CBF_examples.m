%% The KAN and neural CBF examples run and give the documented verdicts

examples = fullfile(nnvroot, 'code', 'nnv', 'examples');
addpath(fullfile(examples, 'NN', 'KAN'), fullfile(examples, 'NNCS', 'NeuralCBF'));

%% Test 1: KAN tour
verify_KAN

%% Test 2: KAN benchmark, every 6th query
T = benchmark_KAN(6);                 % raises an error on a wrong verdict
disp(T)
exact = T(strcmp(T.method, 'exact-star'), :);
assert(exact.unknown == 0, 'exact-star must decide every query');

%% Test 3: Neural CBF benchmark
T = benchmark_NeuralCBF();
disp(T)
refuted = strcmp(T.barrier, 'kan_pwl') | ...
    (strcmp(T.plant, 'van_der_pol') & strcmp(T.barrier, 'relu'));
assert(all(strcmp(T.verdict(refuted), 'REFUTED')));
assert(all(strcmp(T.verdict(~refuted), 'VERIFIED')));

%% Test 4: Pendulum example
verify_pendulum_CBF
