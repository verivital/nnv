function p = scenario_upper(k, n, beta)
% scenario_upper - scenario-approach upper bound on the risk of a decision
%
% Syntax:
%    p = scenario_upper(k, n, beta)
%
% Inputs:
%   - k: complexity, the number of samples the decision depends on. For a fixed
%        property this is the number of violating draws (scalar or array)
%   - n: number of independent samples
%   - beta: allowed failure probability of the bound, in (0, 1)
%
% Output:
%   - p: the risk exceeds p with probability at most beta, for every network and
%        input distribution. An overestimated k still gives a valid bound.
%
% p = 1 - t, where t is the root in (0, 1) of
%    beta/n * sum_{i=k}^{n-1} C(i,k) t^(i-k) = C(n,k) t^(n-k)
%
% Reference: Garatti and Campi, "Non-convex scenario optimization",
% Mathematical Programming, 2025.

    check_prob_counts(k, n, beta);
    p = arrayfun(@(j) solve_bound(j, n, beta), k);
end

function p = solve_bound(k, n, beta)
    if k == n
        p = 1;
        return
    end
    % The sum equals p^-(k+1) * betacdf(p; k+1, n-k), so each step costs O(1)
    logc = gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1);
    g = @(p) log(beta/n) - (k+1)*log(p) + log(betainc(p, k+1, n-k)) - logc - (n-k)*log1p(-p);
    lo = max(k, 1e-6)/n;                  % the root lies above the observed rate
    hi = 1 - 1e-15;
    if g(hi) <= 0
        p = 1;
    else
        p = fzero(g, [lo hi], optimset('TolX', 1e-15));
    end
end
