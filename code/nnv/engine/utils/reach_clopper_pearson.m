function [R, cert] = reach_clopper_pearson(net, inputs, options)
% reach_clopper_pearson - probabilistic reach set certified by the Clopper-Pearson bound
%
% Builds a box from training draws, then counts how many fresh outputs leave it.
% A new output lies in R with probability at least cert.coverage, with confidence
% cert.confidence.
%
% Syntax:
%    [R, cert] = reach_clopper_pearson(net, inputs)
%    [R, cert] = reach_clopper_pearson(net, inputs, options)
%
% Inputs:
%   - net, inputs: as in verify_clopper_pearson
%   - options: struct with the options of verify_clopper_pearson and
%       trainingSamples - draws used to build the box (default 1000)
%       margin          - relative widening of the box on each side (default 0)
%       candidate       - Star or Box to certify instead. It must not depend on
%                         the certification draws
%
% Outputs:
%   - R: Star over the network output (column-major order)
%   - cert: certificate, see verify_clopper_pearson
%
% Example:
%    [R, cert] = reach_clopper_pearson(net, Star(lb, ub), struct('numSamples', 8000));
%    result = verify_specification(R, unsafe);   % holds for a cert.coverage share

    if nargin < 3
        options = struct;
    end
    if ~isfield(options, 'trainingSamples'), options.trainingSamples = 1000; end
    if ~isfield(options, 'margin'), options.margin = 0; end
    options = prob_options(options);
    restore = prob_seed(options.seed); %#ok<NASGU> restores the generator on exit
    options.seed = [];                    % the certification draws continue the stream

    if ~isa(inputs, 'function_handle')
        [xl, xu] = prob_input_bounds(inputs);
        inputs = @() xl + (xu - xl).*rand(size(xl));
    end

    if isfield(options, 'candidate')
        [lb, ub] = prob_input_bounds(options.candidate);
        lb = double(lb(:)); ub = double(ub(:));
    else
        lb = prob_draw(net, inputs); ub = lb;
        for i = 2:options.trainingSamples
            y = prob_draw(net, inputs);
            lb = min(lb, y); ub = max(ub, y);
        end
        pad = options.margin*(ub - lb);
        lb = lb - pad; ub = ub + pad;
    end

    cert = prob_certificate(net, inputs, @(y) any(y < lb | y > ub), options, @clopper_pearson_upper);
    if cert.violations == cert.samples
        error(['Every output lies outside the candidate set, so there is nothing to certify. ' ...
            'Use more trainingSamples or a larger margin.']);
    end
    R = Star(lb, ub);
end
