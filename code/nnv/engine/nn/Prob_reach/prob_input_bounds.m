function [lb, ub] = prob_input_bounds(inputs)
% prob_input_bounds - bounds of an input set, in the shape the network expects
    if isa(inputs, 'ImageStar')
        if isempty(inputs.im_lb)
            [lb, ub] = getRanges(inputs);
        else
            lb = inputs.im_lb; ub = inputs.im_ub;
        end
    elseif isa(inputs, 'Star')
        if isempty(inputs.state_lb)
            B = getBox(inputs);
            lb = B.lb; ub = B.ub;
        else
            lb = inputs.state_lb; ub = inputs.state_ub;
        end
    elseif isa(inputs, 'Box')
        lb = inputs.lb; ub = inputs.ub;
    else
        error('The input must be a Star, ImageStar, Box or function handle.');
    end
end
