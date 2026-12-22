function [y, x] = prob_draw(net, inputs)
% prob_draw - evaluate a network at one random input
%
% Inputs:
%   - net: NN object or function handle y = net(x)
%   - inputs: Star, ImageStar or Box, sampled uniformly over its bounds, or a
%             function handle that returns one random input per call
%
% Outputs:
%   - y: network output as a column vector
%   - x: the input that was drawn

    if isa(inputs, 'function_handle')
        x = inputs();
    else
        [lb, ub] = prob_input_bounds(inputs);
        x = lb + (ub - lb).*rand(size(lb));
    end
    if isa(net, 'function_handle')
        y = net(x);
    else
        y = net.evaluate(x);
    end
    y = double(y(:));
end
