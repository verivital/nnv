function T = cone_lp_benchmark(large)
% cone_lp_benchmark Cone LPs: the same bounds, faster, wherever outputs depend on few neurons.
%
%   T = cone_lp_benchmark()        small networks, a few minutes
%   T = cone_lp_benchmark(true)    larger graphs and images
%
%   Runs approx-star reachability and the final range query twice, with cone LPs
%   switched off and on, and compares every bound. For the CNNs and the dense
%   network, column Contained says that sampled outputs lie in both sets. NNV uses
%   cone LPs by default; nothing in the calls below asks for them. n2v's benchmarks/cone_lp/run.py
%   builds the same graph, convolutional and dense networks.
%
%   The bounds agree up to the solver's tolerance, except after max pooling. That
%   layer asks with an LP whether one pixel can exceed another. Pixels that ReLU
%   sets to zero tie, the solver's tolerance decides, and the relaxation depends on
%   the answer. Both answers are sound.

if nargin < 1, large = false; end
if large, side = 16; im = 24; pooled = 20; width = 100;
else,     side = 9;  im = 14; pooled = 12; width = 60; end

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'GNN', 'PowerFlow'));

cases = {
    'GCN, grid graph',       @() gcn(side)
    'GraphSAGE, grid graph', @() sage(side)
    'GINE, IEEE-24 grid',    @() power_flow('IEEE24')
    'CNN, ReLU',             @() cnn(im, false)
    'CNN, ReLU + max pool',  @() cnn(pooled, true)
    'Dense, ReLU',           @() dense(width)
    };

fprintf('%-24s%9s%13s%13s%11s%18s\n', 'network', 'outputs', 'full LP (s)', ...
    'cone LP (s)', 'speed-up', 'max. difference');
rows = cell(size(cases, 1), 7);
restore = onCleanup(@() setenv('NNV_CONE_LP', ''));
for i = 1:size(cases, 1)
    setenv('NNV_CONE_LP', '0');
    t = tic; a = cases{i, 2}(); slow = toc(t);
    setenv('NNV_CONE_LP', '');
    t = tic; [b, sampled] = cases{i, 2}(); fast = toc(t);
    y = sampled();                      % outputs of the network, not timed
    gap = max(abs(a - b));
    m = numel(a)/2; tol = 1e-6;
    in = isempty(y) || all(y >= max(a(1:m), b(1:m)) - tol & y <= min(a(m+1:end), b(m+1:end)) + tol, 'all');
    rows(i, :) = {cases{i, 1}, m, slow, fast, slow/fast, gap, in};
    fprintf('%-24s%9d%13.2f%13.2f%10.1fx%18.1e\n', rows{i, 1:6});
end
T = cell2table(rows, 'VariableNames', ...
    {'Network', 'Outputs', 'FullLP', 'ConeLP', 'SpeedUp', 'MaxDifference', 'Contained'});
end


function [b, y] = gcn(side)
    F = 4; N = side^2;
    A = grid_adjacency(side) + eye(N);
    s = 1./sqrt(sum(A, 2));
    L1 = GCNLayer('gcn1', weights([F F], 1), zeros(F, 1));
    L2 = GCNLayer('gcn2', weights([F F], 2), zeros(F, 1));
    [b, y] = graph_bounds(GNN({L1, ReluLayer(), L2, ReluLayer()}, A.*(s*s')), N, F);
end

function [b, y] = sage(side)
    F = 4; N = side^2;
    L1 = SAGEConvLayer('sage1', weights([F F], 1), weights([F F], 2), zeros(F, 1));
    L2 = SAGEConvLayer('sage2', weights([F F], 3), weights([F F], 4), zeros(F, 1));
    [b, y] = graph_bounds(GNN({L1, ReluLayer(), L2, ReluLayer()}, grid_adjacency(side)), N, F);
end

function [b, y] = graph_bounds(net, N, F)
    eps = 0.05*ones(N, F);
    out = net.reach(GraphStar(weights([N F], 0), -eps, eps), struct('reachMethod', 'approx-star'));
    [lb, ub] = out.getRanges();
    b = [lb(:); ub(:)]; y = @() [];
end

function [b, y] = power_flow(bus_system)
    r = run_pf_verification(bus_system, 'GINE', 0.01, struct('verbose', false));
    b = double([r.lb(:); r.ub(:)]); y = @() [];
end

function [b, y] = cnn(n, pool)
    c = {conv(1, 4, 1, 1), conv(4, 4, 2, 2), conv(4, 2, 3, 1)};
    if pool
        p = MaxPooling2DLayer('pool', [2 2], [2 2], [0 0 0 0]);
        layers = {c{1}, ReluLayer(), p, c{3}, ReluLayer()};
    else
        layers = {c{1}, ReluLayer(), c{2}, ReluLayer(), c{3}, ReluLayer()};
    end
    x = weights([n n], 0);
    [b, y] = network_bounds(NN(layers), ImageStar(x - 0.05, x + 0.05), x);
end

function L = conv(in, out, k, stride)
    L = Conv2DLayer(sprintf('conv%d', k), weights([3 3 in out], k), zeros(1, 1, out), ...
        [1 1 1 1], [stride stride], [1 1]);
end

function [b, y] = dense(width)
    sizes = [20 width width 10];
    layers = {};
    for k = 1:3
        W = weights([sizes(k+1) sizes(k)], k)/4;
        layers = [layers {FullyConnectedLayer(W, zeros(sizes(k+1), 1)), ReluLayer()}]; %#ok<AGROW>
    end
    [b, y] = network_bounds(NN(layers(1:end-1)), Star(-0.05*ones(20, 1), 0.05*ones(20, 1)), zeros(20, 1));
end

function [b, y] = network_bounds(net, input, x)
    out = net.reach(input, struct('reachMethod', 'approx-star'));
    if iscell(out), out = out{1}; end
    if isa(out, 'ImageStar'), out = out.toStar(); end
    ids = 1:out.dim;
    b = [out.getMins(ids, 'single', [], 'linprog'); out.getMaxs(ids, 'single', [], 'linprog')];
    y = @() samples(net, x);
end

function y = samples(net, x)
    y = zeros(numel(net.evaluate(x)), 200);
    for i = 1:200
        z = net.evaluate(x + 0.1*rand(size(x)) - 0.05);
        y(:, i) = z(:);
    end
end

function A = grid_adjacency(side)
% Adjacency matrix of a side x side grid graph.
    path = diag(ones(side-1, 1), 1); path = path + path';
    A = kron(path, eye(side)) + kron(eye(side), path);
end

function w = weights(shape, k)
% Reproducible weights, the same as in n2v's benchmark.
    w = reshape(cos(k + 1.7*(1:prod(shape)).^2)/2, shape);
end
