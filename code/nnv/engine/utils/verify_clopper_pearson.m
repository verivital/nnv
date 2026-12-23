function cert = verify_clopper_pearson(net, inputs, unsafe, options)
% verify_clopper_pearson - bound the probability that a random input violates a property
%
% Draws inputs, counts the violations and inverts the binomial tail. The network
% is only evaluated, so any architecture works.
%
% Syntax:
%    cert = verify_clopper_pearson(net, inputs, unsafe)
%    cert = verify_clopper_pearson(net, inputs, unsafe, options)
%
% Inputs:
%   - net: NN object, or a function handle y = net(x)
%   - inputs: Star, ImageStar or Box, sampled uniformly over its bounds, or a
%             function handle that returns one random input per call. A set that is
%             too narrow for the precision of the network is refused
%   - unsafe: HalfSpace, an array of them (their union), or a function handle that
%             is true when an output violates the property. NaN outputs always count
%             as violations
%   - options: struct with the optional fields
%       numSamples - number of draws N (default 1000)
%       beta       - failure probability of the certificate (default 1e-6)
%       tau        - tolerated violation rate (default 0.05)
%       seed       - seed for the draws (default: current generator)
%       precision  - precision in which a function handle computes, 'single' (default)
%                    or 'double'. The precision of an NN object is found from it
%
% Output:
%   - cert: struct with the fields
%       certified      - true when bound <= tau; false is an abstention
%       bound          - upper bound on the violation probability
%       confidence     - 1 - beta
%       violations, samples, coverage, tau, counterexample, message
%
% The property must be chosen before sampling. To certify K properties jointly
% at level beta, use beta/K for each. The same holds for running again with new
% seeds until a certificate appears: for up to R attempts, use beta/R.
%
% Example:
%    X = Star(lb, ub);
%    cert = verify_clopper_pearson(net, X, @(y) y(label) < max(y));
%    disp(cert.message)
%
% Reference: Wooding and Johnson, "Roger? Probabilistic Certificates for
% Safety-Critical ATC Speech Recognition", TMLR, 2026.

    if nargin < 4
        options = struct;
    end
    cert = prob_certificate(net, inputs, prob_unsafe(unsafe), options, @clopper_pearson_upper);
end
