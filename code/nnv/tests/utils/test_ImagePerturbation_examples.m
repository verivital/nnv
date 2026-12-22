% The image perturbation examples run and give the verdicts of n2v

addpath(fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'Perturbations'));

%% Test 1: The networks are those of n2v
[nets, images] = load_mnist_networks();
data = load('mnist_networks.mat');
names = {'fc', 'cnn'};
for n = 1:2
    for i = 1:10
        y = nets.(names{n}).evaluate(images(:, :, i));
        assert(max(abs(double(y(:)) - data.scores(i, :, n)')) < 1e-4);
    end
end

%% Test 2: Tour
verify_perturbations
close all

%% Test 3: Benchmark on the digit 7
T = benchmark_perturbations(7);
assert(all(T.wrong == 0), 'a proof is wrong');
robustFC = logical([1 1 1 1 1 0 0 1 0 0]');
robustCNN = logical([1 1 1 1 1 1 1 1 1 0]');
assert(isequal(T.robust == 1, [robustFC; robustCNN]));
