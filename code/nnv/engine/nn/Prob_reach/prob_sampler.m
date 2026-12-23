function draw = prob_sampler(net, inputs)
% prob_sampler - random inputs for the probabilistic methods
%
% Syntax:
%    draw = prob_sampler(net, inputs)     % x = draw() is one random input
%
% Inputs:
%   - net: NN object or function handle y = net(x)
%   - inputs: Star, ImageStar or Box, sampled uniformly over its bounds, or a
%             function handle that returns one random input per call
%
% A network in single precision sees an input only after it is rounded to single.
% On a side of the box that holds few such numbers, the rounded inputs bunch up on
% a few points or leave the box, and a certificate would describe another input
% set. Such a box is refused. Otherwise every input is a number of the precision
% of the network and lies in the box. The same holds for double precision, where
% the limit is far smaller.

    if isa(inputs, 'function_handle')
        draw = inputs;
        return;
    end

    [lb, ub] = prob_input_bounds(inputs);    % can need linear programs: only once
    if isa(net, 'function_handle')
        y = net(lb);
    else
        y = net.evaluate(lb);
    end
    if isa(y, 'single') || isa(lb, 'single') || isa(ub, 'single')
        precision = 'single';
    else
        precision = 'double';
    end

    fewest = 1024;                           % numbers along a side of the box
    l = double(lb); u = double(ub);
    low = cast(l, precision); high = cast(u, precision);
    % the numbers are spaced widest at the end of the side farther from zero
    spacing = double(eps(max(abs(low), abs(high))));
    wide = u > l;
    narrow = find(wide & ~(u - l >= fewest*spacing), 1);
    if ~isempty(narrow)
        if strcmp(precision, 'single')
            advice = ['Use the network in double precision, e.g. ' ...
                'net = net.changeParamsPrecision(''double''), with bounds in double precision.'];
        else
            advice = 'Widen the box.';
        end
        error(['Side %d of the input box, [%.17g, %.17g], is too narrow for %s precision: it ' ...
            'holds about %.0f numbers of that precision, and a certificate needs at least %d, ' ...
            'or the random inputs would not be spread evenly over the box. %s'], ...
            narrow, l(narrow), u(narrow), precision, (u(narrow) - l(narrow))/spacing(narrow), ...
            fewest, advice);
    end

    % the outermost numbers of that precision in the box
    low = double(low); high = double(high);
    low(wide & low < l) = low(wide & low < l) + spacing(wide & low < l);
    high(wide & high > u) = high(wide & high > u) - spacing(wide & high > u);
    draw = @() min(max(double(cast(l + (u - l).*rand(size(l)), precision)), low), high);
end
