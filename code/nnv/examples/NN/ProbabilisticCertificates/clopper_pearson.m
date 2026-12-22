%% Clopper-Pearson certificates next to star-set reachability
%  Network: seven ReLU layers, 3 inputs and 2 outputs (Tutorial/NN/compareReachability).
%  1. Certified reach set, compared with approx-star and fresh samples.
%  2. A property that fails on some inputs still gets a certificate.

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

%% 1. Reach sets
tic;
S = net.reach(X, struct('reachMethod', 'approx-star'));
[sl, su] = S(1).getRanges;
tStar = toc;

fprintf('%-24s %11s %10s %12s %8s\n', 'method', 'mean width', 'coverage', 'measured', 'time');
Y = zeros(2, 20000);
rng(1);
for i = 1:size(Y, 2)
    Y(:, i) = net.evaluate(rand(3, 1));
end
fprintf('%-24s %11.3f %10s %11.3f%% %7.2fs\n', 'approx-star', mean(su - sl), 'all', ...
    100*mean(all(Y >= sl & Y <= su, 1)), tStar);
for margin = [0 0.05]
    tic;
    [R, cert] = reach_clopper_pearson(net, X, ...
        struct('numSamples', 4000, 'margin', margin, 'seed', 0));
    t = toc;
    B = R.getBox;
    fprintf('%-24s %11.3f %9.3f%% %11.3f%% %7.2fs\n', ...
        sprintf('clopper-pearson, %g%%', 100*margin), mean(B.ub - B.lb), 100*cert.coverage, ...
        100*mean(all(Y >= B.lb & Y <= B.ub, 1)), t);
end

%% 2. Property: the first output stays below a threshold
fprintf('\n%12s %12s %12s %12s\n', 'threshold', 'violations', 'bound', 'certified');
ys = sort(Y(1, :));
for q = [0.9 0.98 0.999]
    limit = ys(round(q*numel(ys)));
    cert = verify_clopper_pearson(net, X, HalfSpace([-1 0], -limit), struct('seed', 0));
    fprintf('%12.3f %12d %11.2f%% %12d\n', limit, cert.violations, 100*cert.bound, cert.certified);
end
