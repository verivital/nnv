function precision = prob_precision(net, lb, ub, wanted)
% prob_precision - the precision in which a network sees its inputs
%
% Syntax:
%    precision = prob_precision(net, lb, ub)
%    precision = prob_precision(net, lb, ub, wanted)
%
% Inputs:
%   - net: NN object or function handle y = net(x)
%   - lb, ub: bounds of the input set
%   - wanted: the option 'precision' of the user: 'single', 'double' or '' (default)
%
% Output:
%   - precision: 'single' or 'double'
%
% The class of an output does not tell the precision: code that computes in single
% can return double. A function handle therefore counts as single unless the user
% says otherwise. An NN object counts as double only if its output is double and no
% layer holds numbers in single precision.

    if nargin < 4
        wanted = '';
    end
    if isa(net, 'function_handle')
        precision = 'single';
        if ~isempty(wanted)
            precision = char(wanted);
        end
    else
        precision = 'double';
        if holds_single(net.Layers, 0) || isa(net.evaluate(lb), 'single')
            precision = 'single';
        end
        if ~isempty(wanted) && ~strcmp(wanted, precision)
            error(['The network computes in %s precision, so the option ''precision'' cannot be ' ...
                '''%s''. Convert the network instead: net = net.changeParamsPrecision(''%s'').'], ...
                precision, char(wanted), char(wanted));
        end
    end
    if isa(lb, 'single') || isa(ub, 'single')
        precision = 'single';
    end
end

function yes = holds_single(v, depth)
% True when v is a nonempty array in single precision or contains one. The depth
% ends the search in objects that refer to each other.
    yes = false;
    if isempty(v) || depth > 8
        return;
    elseif isa(v, 'gpuArray') || isa(v, 'dlarray')
        yes = strcmp(underlyingType(v), 'single');
    elseif isnumeric(v)
        yes = isa(v, 'single');
    elseif iscell(v)
        for i = 1:numel(v)
            yes = yes || holds_single(v{i}, depth + 1);
        end
    elseif isa(v, 'containers.Map')
        yes = holds_single(values(v), depth + 1);
    elseif istable(v)
        yes = holds_single(table2cell(v), depth + 1);
    elseif isstruct(v) || isobject(v)
        if isstruct(v)
            names = fieldnames(v);
        else
            names = properties(v);
        end
        for i = 1:numel(v)
            for j = 1:numel(names)
                try
                    value = v(i).(names{j});
                catch
                    value = single(1);       % cannot be read: assume the worst
                end
                yes = yes || holds_single(value, depth + 1);
            end
        end
    end
end
