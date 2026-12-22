function net = load_barrier(name)
% net = load_barrier(name)
% Load one of the barrier networks in networks/, for example 'pendulum_tanh'.
% These were fitted to a quadratic barrier by regression, which proves nothing.

    file = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NNCS', 'NeuralCBF', ...
        'networks', [name '.mat']);
    d = load(file);
    if isfield(d, 'coef')
        net = load_KAN_from_mat(file);
        return
    end
    layers = {FullyConnectedLayer(d.W{1}, d.b{1})};
    for i = 2:numel(d.W)
        switch char(d.activation)
            case 'relu', act = ReluLayer(sprintf('relu_%d', i));
            case 'tanh', act = TanhLayer(sprintf('tanh_%d', i));
            case 'silu', act = SiLULayer(sprintf('silu_%d', i));
        end
        layers = [layers, {act, FullyConnectedLayer(d.W{i}, d.b{i})}]; %#ok<AGROW>
    end
    net = NN(layers, [], size(d.W{1}, 2), size(d.W{end}, 1), name);
end
