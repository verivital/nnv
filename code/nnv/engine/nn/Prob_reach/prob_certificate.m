function cert = prob_certificate(net, inputs, violates, options, bound, stream)
% prob_certificate - sample a network, count violations and bound their probability
%
% Shared by verify_clopper_pearson and the other sampling-based methods.
%
% Inputs:
%   - net, inputs: see prob_draw
%   - violates: function handle, true when an output violates the property
%   - options: struct with numSamples (1000), beta (1e-6), tau (0.05), seed ([])
%   - bound: function handle bound(k, n, beta)
%   - stream: random stream of the seed, see prob_seed (default 1)
%
% Output:
%   - cert: struct with the fields listed in verify_clopper_pearson

    if nargin < 6
        stream = 1;
    end
    options = prob_options(options);
    restore = prob_seed(options.seed, stream); %#ok<NASGU> restores the generator on exit

    % Bounds of a set can need linear programs: compute them once
    if ~isa(inputs, 'function_handle')
        [lb, ub] = prob_input_bounds(inputs);
        inputs = @() lb + (ub - lb).*rand(size(lb));
    end

    k = 0;
    counterexample = [];
    for i = 1:options.numSamples
        [y, x] = prob_draw(net, inputs);
        v = violates(y);
        if ~isscalar(v)
            error('The property must return one true or false per output, but it returned %d values.', numel(v));
        end
        if v || any(isnan(y))             % an undefined output is a violation
            k = k + 1;
            if isempty(counterexample)
                counterexample = x;
            end
        end
    end

    n = options.numSamples;
    cert = struct;
    cert.violations = k;
    cert.samples = n;
    cert.bound = bound(k, n, options.beta);
    cert.coverage = 1 - cert.bound;
    cert.confidence = 1 - options.beta;
    cert.tau = options.tau;
    cert.certified = cert.bound <= options.tau;
    cert.counterexample = counterexample;
    cert.message = sprintf(['With confidence 1 - %g, the violation probability is at most ' ...
        '%s%% (%d of %d draws violated)'], options.beta, prob_percent(cert.bound), k, n);
end
