function nn = load_KAN_from_mat(matfile, scaled)
% nn = load_KAN_from_mat(matfile)
% nn = load_KAN_from_mat(matfile, true)
%
% Load a Kolmogorov-Arnold network as an NN object with KANLayer layers.
%
% - Inputs
%     matfile = file with one cell per layer in
%                 coef  -> outputs x inputs x basis functions (G + k)
%                 grid  -> inputs x knots (G + 2k + 1), extension knots included
%                 base  -> outputs x inputs weights of the SiLU branch, or []
%               and the vector
%                 order -> spline order k of each layer
%     scaled  = true: also apply the scaling stored in the file, with the
%               variables x_center, x_halfspan, y_mean and y_std, as affine
%               layers before and after the KAN (default: false)
% - Output
%     nn = NN object
%
% The n2v toolbox writes such files from Python, also for efficient-kan and pykan
% models:  save_kan(convert_kan(model), 'net.mat')

    d = load(matfile);
    if ~all(isfield(d, {'coef', 'grid', 'base', 'order'}))
        error('Wrong matfile format: a KAN needs the variables coef, grid, base and order');
    end
    if ~iscell(d.coef) || ~iscell(d.grid) || ~iscell(d.base)
        error('Wrong matfile format: coef, grid and base must be cell arrays');
    end
    n = numel(d.coef);
    if numel(d.grid) ~= n || numel(d.base) ~= n || numel(d.order) ~= n
        error('Wrong matfile format: coef, grid, base and order must have one entry per layer');
    end

    layers = cell(1, n);
    for i = 1:n
        layers{i} = KANLayer(sprintf('kan_%d', i), d.coef{i}, d.grid{i}, d.order(i), d.base{i});
        if i > 1 && layers{i}.InputSize ~= layers{i-1}.OutputSize
            error('Layer %d expects %d inputs, layer %d has %d outputs', ...
                i, layers{i}.InputSize, i - 1, layers{i-1}.OutputSize);
        end
    end
    inputSize = layers{1}.InputSize;
    outputSize = layers{n}.OutputSize;

    if nargin > 1 && scaled
        if ~all(isfield(d, {'x_center', 'x_halfspan', 'y_mean', 'y_std'}))
            error('The file has no scaling (x_center, x_halfspan, y_mean, y_std)');
        end
        pre = FullyConnectedLayer('scale_in', diag(1 ./ d.x_halfspan(:)), ...
            -d.x_center(:) ./ d.x_halfspan(:));
        post = FullyConnectedLayer('scale_out', diag(d.y_std(:)), d.y_mean(:));
        layers = [{pre}, layers, {post}];
    end
    nn = NN(layers, [], inputSize, outputSize, 'kan');
end
