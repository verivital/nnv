function prob_check_width(l, u, precision)
% prob_check_width - refuse a box that is too narrow for random inputs
%
% Syntax:
%    prob_check_width(l, u, precision)
%
% Inputs:
%   - l, u: bounds of the box, in double precision
%   - precision: 'single' or 'double', the precision in which the network computes
%
% A side needs at least 1024 numbers of that precision, unless it is a single point.
% With fewer, the network would round all inputs to a few points, and a certificate
% would say little about the function that the network stands for.

    fewest = 1024;                           % numbers along a side of the box
    % the numbers are spaced widest at the end of the side farther from zero
    spacing = double(eps(cast(max(abs(l), abs(u)), precision)));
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
            'or the network would round all inputs to a few points. %s'], ...
            narrow, l(narrow), u(narrow), precision, (u(narrow) - l(narrow))/spacing(narrow), ...
            fewest, advice);
    end
end
