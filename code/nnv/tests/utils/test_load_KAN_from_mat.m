%% Tests for load_KAN_from_mat

nets = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN', 'networks');

%% Test 1: Load a network
net = load_KAN_from_mat(fullfile(nets, 'annulus_cubic.mat'));
assert(isa(net, 'NN') && isa(net.Layers{1}, 'KANLayer'));
assert(net.InputSize == 2 && net.OutputSize == net.Layers{end}.OutputSize);
assert(net.Layers{1}.SplineOrder == 3 && ~isempty(net.Layers{1}.BaseWeights));

%% Test 2: Stored input and output scaling becomes two affine layers
file = fullfile(nets, 'pendulum_barrier_pwl.mat');
raw = load_KAN_from_mat(file);
net = load_KAN_from_mat(file, true);
d = load(file); x = [0.3; -0.2];
y = raw.evaluate((x - d.x_center) ./ d.x_halfspan) .* d.y_std + d.y_mean;
assert(isa(net.Layers{1}, 'FullyConnectedLayer') && abs(net.evaluate(x) - y) < 1e-12);

%% Test 3: Other files are refused
f = [tempname '.mat']; W = eye(2); save(f, 'W');
failed = false;
try
    load_KAN_from_mat(f);
catch
    failed = true;
end
delete(f);
assert(failed);
