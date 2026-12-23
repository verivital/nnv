function draw = prob_sampler(net, inputs, precision)
% prob_sampler - random inputs for the probabilistic methods
%
% Syntax:
%    draw = prob_sampler(net, inputs)     % x = draw() is one random input
%    draw = prob_sampler(net, inputs, precision)
%
% Inputs:
%   - net: NN object or function handle y = net(x)
%   - inputs: Star, ImageStar or Box, sampled uniformly over its bounds, or a
%             function handle that returns one random input per call
%   - precision: 'single', 'double' or '' (default), see prob_precision
%
% Every input is uniform over the box and is given to the network as drawn, so a
% certificate holds for the network as it runs, with its own rounding.
%
% A box is refused when one of its sides holds few numbers of the precision of the
% network. The network would round all inputs to a few points, and a certificate
% would say little about the function that the network stands for.

    if nargin < 3
        precision = '';
    end
    if isa(inputs, 'function_handle')
        draw = inputs;
        return;
    end

    [lb, ub] = prob_input_bounds(inputs);    % can need linear programs: only once
    precision = prob_precision(net, lb, ub, precision);

    l = double(lb); u = double(ub);
    prob_check_width(l, u, precision);
    if isa(lb, 'single') && isa(ub, 'single')
        type = 'single';                     % rounding stays between two single bounds
    else
        type = 'double';
    end
    draw = @() cast(min(l + (u - l).*rand(size(l)), u), type);
end
