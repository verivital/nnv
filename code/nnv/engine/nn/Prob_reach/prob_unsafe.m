function violates = prob_unsafe(unsafe)
% prob_unsafe - turn an unsafe region into a function handle on the output
%
% Input:
%   - unsafe: HalfSpace, an array of them (their union), or a function handle
    if isa(unsafe, 'function_handle')
        violates = unsafe;
    elseif isa(unsafe, 'HalfSpace')
        G = cell(1, numel(unsafe)); g = G;
        for i = 1:numel(unsafe)
            G{i} = double(unsafe(i).G); g{i} = double(unsafe(i).g);
        end
        violates = @(y) any(cellfun(@(A, b) ~any(A*y > b), G, g));   % NaN counts as inside
    else
        error('The property must be a HalfSpace, an array of HalfSpaces or a function handle.');
    end
end
