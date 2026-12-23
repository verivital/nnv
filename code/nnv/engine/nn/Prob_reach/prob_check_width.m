function [low, high, spacing] = prob_check_width(l, u, precision)
% prob_check_width - refuse a box that is too narrow for random inputs
%
% Syntax:
%    prob_check_width(l, u, precision)
%    [low, high, spacing] = prob_check_width(l, u, precision)
%
% Inputs:
%   - l, u: bounds of the box, in double precision
%   - precision: 'single' or 'double', the precision in which the network computes
%
% Outputs:
%   - low, high: the bounds rounded to that precision, as doubles
%   - spacing: the largest distance between two numbers of that precision on each side
%
% A side needs at least 1024 numbers of that precision, unless it is a single point.
% With fewer, the rounded inputs would not be spread evenly over the box, and
% a certificate would describe another input set.

    fewest = 1024;                           % numbers along a side of the box
    low = cast(l, precision); high = cast(u, precision);
    % the numbers are spaced widest at the end of the side farther from zero
    spacing = double(eps(max(abs(low), abs(high))));
    narrow = find(u > l & ~(u - l >= fewest*spacing), 1);
    if ~isempty(narrow)
        if strcmp(precision, 'single')
            advice = ['Compute in double precision, with bounds in double precision: use ' ...
                'net.changeParamsPrecision(''double'') for an NN, or pass the option ''precision'', ' ...
                '''double'' for a function handle that does compute in double precision.'];
        else
            advice = 'Widen the box.';
        end
        error(['Side %d of the input box, [%.17g, %.17g], is too narrow for %s precision: it ' ...
            'holds about %.0f numbers of that precision, and a certificate needs at least %d, ' ...
            'or the random inputs would not be spread evenly over the box. %s'], ...
            narrow, l(narrow), u(narrow), precision, (u(narrow) - l(narrow))/spacing(narrow), ...
            fewest, advice);
    end
    low = double(low); high = double(high);
end
