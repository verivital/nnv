function options = prob_options(options)
% prob_options - defaults and checks for the sampling-based certificates
    defaults = struct('numSamples', 1000, 'beta', 1e-6, 'tau', 0.05, 'seed', [], 'precision', '');
    names = fieldnames(defaults);
    for i = 1:numel(names)
        if ~isfield(options, names{i})
            options.(names{i}) = defaults.(names{i});
        end
    end
    if options.numSamples < 1 || options.numSamples ~= floor(options.numSamples)
        error('numSamples must be a positive integer.');
    end
    if ~(options.beta > 0 && options.beta < 1) || ~(options.tau > 0 && options.tau < 1)
        error('beta and tau must be between 0 and 1.');
    end
    if ~isempty(options.precision) && ~any(strcmp(options.precision, {'single', 'double'}))
        error('precision must be ''single'' or ''double''.');
    end
end
