%% Scenario approach: reach sets certified by the samples that built them
%  Network: seven ReLU layers, 3 inputs and 2 outputs (Tutorial/NN/compareReachability).
%  Every method gets the same number of network evaluations.

data = load(fullfile(nnvroot, 'code', 'nnv', 'examples', 'Tutorial', 'NN', ...
    'compareReachability', 'NeuralNetwork7_3.mat'));
n = length(data.b);
Layers = cell(1, n);
for i = 1:n-1
    Layers{i} = LayerS(data.W{1, i}, data.b{1, i}, 'poslin');
end
Layers{n} = LayerS(data.W{1, n}, data.b{1, n}, 'purelin');
net = NN(Layers);
X = Star(zeros(3, 1), ones(3, 1));

budget = 4000;
half = struct('numSamples', budget/2, 'trainingSamples', budget/2, 'seed', 0);
wide = half; wide.margin = 0.05;
runs = {'scenario', @() reach_scenario(net, X, struct('numSamples', budget, 'seed', 0)); ...
        'clopper-pearson', @() reach_clopper_pearson(net, X, half); ...
        'clopper-pearson, 5%', @() reach_clopper_pearson(net, X, wide)};

rng(1);
Y = zeros(2, 20000);
for i = 1:size(Y, 2)
    Y(:, i) = net.evaluate(rand(3, 1));
end

fprintf('%-22s %11s %10s %10s %8s\n', 'method', 'mean width', 'coverage', 'measured', 'time');
for i = 1:size(runs, 1)
    tic;
    [R, cert] = runs{i, 2}();
    t = toc;
    B = R.getBox;
    fprintf('%-22s %11.3f %9.3f%% %9.3f%% %7.2fs\n', runs{i, 1}, mean(B.ub - B.lb), ...
        100*cert.coverage, 100*mean(all(Y >= B.lb & Y <= B.ub, 1)), t);
end
