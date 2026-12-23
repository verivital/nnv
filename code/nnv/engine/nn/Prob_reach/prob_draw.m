function [y, x] = prob_draw(net, inputs)
% prob_draw - evaluate a network at one random input
%
% Inputs:
%   - net: NN object or function handle y = net(x)
%   - inputs: function handle that returns one random input per call, see prob_sampler
%
% Outputs:
%   - y: network output as a column vector
%   - x: the input that was drawn

    x = inputs();
    if isa(net, 'function_handle')
        y = net(x);
    else
        y = net.evaluate(x);
    end
    y = double(y(:));
end
