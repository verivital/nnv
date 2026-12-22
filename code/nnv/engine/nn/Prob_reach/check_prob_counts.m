function check_prob_counts(k, n, beta)
% check_prob_counts - validate the arguments of the probabilistic bounds
    if ~isscalar(n) || n < 1 || n ~= floor(n)
        error('The number of samples must be a positive integer.');
    end
    if any(k(:) < 0) || any(k(:) > n) || any(k(:) ~= floor(k(:)))
        error('The violation count must be an integer between 0 and the number of samples.');
    end
    if ~isscalar(beta) || ~(beta > 0 && beta < 1)
        error('beta must be between 0 and 1.');
    end
end
