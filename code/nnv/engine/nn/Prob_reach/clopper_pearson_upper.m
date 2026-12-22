function p = clopper_pearson_upper(k, n, beta)
% clopper_pearson_upper - exact upper confidence limit on a violation probability
%
% Syntax:
%    p = clopper_pearson_upper(k, n, beta)
%
% Inputs:
%   - k: number of violating draws (scalar or array)
%   - n: number of independent draws
%   - beta: allowed failure probability of the bound, in (0, 1)
%
% Output:
%   - p: the violation probability exceeds p with probability at most beta,
%        for every network and every input distribution
%
% Example: clopper_pearson_upper(0, 1000, 1e-6) is 0.0137, so 1000 draws without
% a violation bound the violation probability by 1.37%.
%
% Reference: Wooding and Johnson, "Roger? Probabilistic Certificates for
% Safety-Critical ATC Speech Recognition", TMLR, 2026.

    check_prob_counts(k, n, beta);
    p = ones(size(k));
    i = k < n;
    p(i) = betaincinv(beta, k(i) + 1, n - k(i), 'upper');
end
