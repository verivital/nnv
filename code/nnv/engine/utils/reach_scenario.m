function [R, cert] = reach_scenario(net, inputs, options)
% reach_scenario - probabilistic reach set certified by the scenario approach
%
% Returns the smallest box around all sampled outputs. The box depends only on the
% few samples that touch its faces, at most two per output, and their number gives
% the bound. The same samples build and certify the set: none are held out.
%
% Syntax:
%    [R, cert] = reach_scenario(net, inputs)
%    [R, cert] = reach_scenario(net, inputs, options)
%
% Inputs:
%   - net, inputs: as in verify_clopper_pearson
%   - options: struct with the optional fields numSamples (1000), beta (1e-6), seed
%
% Outputs:
%   - R: Star over the network output (column-major order)
%   - cert: struct with the fields
%       coverage   - a new output lies in R with at least this probability
%       confidence - 1 - beta
%       bound      - 1 - coverage
%       support    - number of samples the box rests on
%       samples, message
%
% To trade a wider box for a higher coverage, use the margin option of
% reach_clopper_pearson.
%
% Example:
%    [R, cert] = reach_scenario(net, Star(lb, ub), struct('numSamples', 4000));
%    disp(cert.message)
%
% Reference: Garatti and Campi, "Non-convex scenario optimization",
% Mathematical Programming, 2025.

    if nargin < 3
        options = struct;
    end
    options = prob_options(options);
    restore = prob_seed(options.seed); %#ok<NASGU> restores the generator on exit
    if ~isa(inputs, 'function_handle')
        [xl, xu] = prob_input_bounds(inputs);
        inputs = @() xl + (xu - xl).*rand(size(xl));
    end

    n = options.numSamples;
    y = prob_draw(net, inputs);
    Y = [y zeros(numel(y), n - 1)];
    for i = 2:n
        Y(:, i) = prob_draw(net, inputs);
    end
    lb = min(Y, [], 2);
    ub = max(Y, [], 2);

    k = support_size([Y == lb; Y == ub]);
    if k == n
        error(['Every sample supports the box, so there is nothing to certify. ' ...
            'Increase numSamples or use reach_clopper_pearson.']);
    end

    R = Star(lb, ub);
    cert = struct;
    cert.support = k;
    cert.samples = n;
    cert.bound = scenario_upper(k, n, options.beta);
    cert.coverage = 1 - cert.bound;
    cert.confidence = 1 - options.beta;
    cert.message = sprintf(['With confidence 1 - %g, a new output lies in the set with ' ...
        'probability at least %.2f%% (%d samples, %d on its faces)'], ...
        options.beta, 100*cert.coverage, n, k);
end

function k = support_size(onFace)
% Number of samples that touch every face of the box: a greedy cover, so an upper
% bound on the complexity.
    k = 0;
    while ~isempty(onFace)
        [~, i] = max(sum(onFace, 1));
        onFace = onFace(~onFace(:, i), :);
        k = k + 1;
    end
end
