function cert = verify_scenario(net, inputs, unsafe, options)
% verify_scenario - bound the violation probability with the scenario approach
%
% Takes the arguments of verify_clopper_pearson and returns the same certificate,
% with the scenario bound in place of the exact binomial one. For a property that
% is fixed before sampling, verify_clopper_pearson is slightly tighter.
%
% Syntax:
%    cert = verify_scenario(net, inputs, unsafe)
%    cert = verify_scenario(net, inputs, unsafe, options)
%
% See also verify_clopper_pearson, reach_scenario, scenario_upper

    if nargin < 4
        options = struct;
    end
    cert = prob_certificate(net, inputs, prob_unsafe(unsafe), options, @scenario_upper);
end
