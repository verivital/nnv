classdef DualInterval
    % DualInterval - interval of a vector function with intervals of its derivatives
    %
    % Evaluating a function handle on DualInterval.variable(lb, ub) returns bounds of
    % its values and of its partial derivatives over the box, by forward
    % differentiation. NeuralCBF uses it to linearise the dynamics.
    %
    % Supported: + - * / ^ (and .* ./ .^) with integer powers, matrices of numbers
    % times a vector, sin, cos, exp, log, sqrt, tanh, sum, [a; b], and reading and
    % assigning entries. Every value is a column vector. Anything else, a row vector included, raises
    % an error, and NeuralCBF then does without.
    %
    % Example
    %   y = f(DualInterval.variable(lb, ub));     % y.v values, y.lo <= Jacobian <= y.hi
    %
    % See also NeuralCBF

    properties (SetAccess = private)
        v = [];      % CORA interval, m x 1
        lo = [];     % lower bounds of the derivatives, m x n
        hi = [];     % upper bounds
    end

    methods (Static)

        function x = variable(lb, ub)
            % The state itself, lb <= x <= ub
            x = DualInterval(interval(lb(:), ub(:)), eye(numel(lb)), eye(numel(lb)));
        end

    end

    methods

        function obj = DualInterval(v, lo, hi)
            % @v: m x 1 interval, @lo, @hi: m x n bounds of the derivatives
            pad = 1e-15*max(abs(lo), abs(hi));
            obj.v = v; obj.lo = lo - pad; obj.hi = hi + pad;
        end

        function n = numArgumentsFromSubscript(~, ~, ~)
            n = 1;                                    % one object, whatever its length
        end

        function m = length(obj)
            m = size(obj.lo, 1);
        end

        function m = numel(obj, varargin)
            m = size(obj.lo, 1);
        end

        function bool = isscalar(obj)
            bool = size(obj.lo, 1) == 1;
        end

        function varargout = size(obj, varargin)
            s = [size(obj.lo, 1), 1];
            if nargin > 1
                varargout = {s(varargin{1})};
            elseif nargout > 1
                varargout = num2cell(s);
            else
                varargout = {s};
            end
        end

        function i = end(obj, ~, ~)
            i = size(obj.lo, 1);
        end

        function varargout = subsref(obj, S)
            if strcmp(S(1).type, '()')
                i = S(1).subs{1};
                m = size(obj.lo, 1);
                all_ = (1:m)';
                i = all_(i);
                if numel(S(1).subs) > 1 && ~isequal(S(1).subs{2}, 1) && ~ischar(S(1).subs{2})
                    error('A DualInterval is a column vector');
                end
                y = DualInterval(DualInterval.pick(obj.v, i), obj.lo(i, :), obj.hi(i, :));
                if numel(S) > 1
                    y = subsref(y, S(2:end));
                end
                varargout = {y};
            else
                [varargout{1:max(nargout, 1)}] = builtin('subsref', obj, S);
            end
        end

        function obj = subsasgn(obj, S, y)
            % obj(i) = y, also where obj is a number or does not exist yet
            if numel(S) > 1 || ~strcmp(S.type, '()') || numel(S.subs) > 2
                error('No derivative rule for this assignment');
            end
            if numel(S.subs) == 2 && ~isequal(S.subs{2}, 1) && ~ischar(S.subs{2})
                error('A DualInterval is a column vector');
            end
            if isa(y, 'DualInterval'), n = size(y.lo, 2); else, n = size(obj.lo, 2); end
            y = DualInterval.lift(y, n);
            if builtin('isempty', obj)
                l = zeros(0, 1); u = l; dl = zeros(0, n); du = dl;
            else
                obj = DualInterval.lift(obj, n);
                l = infimum(obj.v); u = supremum(obj.v); dl = obj.lo; du = obj.hi;
            end
            i = S.subs{1};
            if ischar(i)
                i = 1:numel(l);
            elseif islogical(i)
                i = find(i);
            end
            k = numel(i); m = size(y.lo, 1);
            if m == 1
                j = ones(k, 1);
            elseif m == k
                j = 1:k;
            else
                error('The sides of the assignment have different lengths');
            end
            new = numel(l)+1:max([i(:); 0]);          % entries that are skipped are 0
            l(new, 1) = 0; u(new, 1) = 0; dl(new, 1:n) = 0; du(new, 1:n) = 0;
            yl = infimum(y.v); yu = supremum(y.v);
            l(i) = yl(j); u(i) = yu(j); dl(i, :) = y.lo(j, :); du(i, :) = y.hi(j, :);
            obj = DualInterval(interval(l, u), dl, du);
        end

        function z = plus(x, y)
            [x, y] = DualInterval.pair(x, y);
            z = DualInterval(x.v + y.v, x.lo + y.lo, x.hi + y.hi);
        end

        function y = uminus(x)
            y = DualInterval(-x.v, -x.hi, -x.lo);
        end

        function x = uplus(x)
        end

        function z = minus(x, y)
            z = plus(x, -y);
        end

        function z = times(x, y)
            [x, y] = DualInterval.pair(x, y);
            [a, b] = DualInterval.scale(x.v, y.lo, y.hi);
            [c, d] = DualInterval.scale(y.v, x.lo, x.hi);
            z = DualInterval(x.v .* y.v, a + c, b + d);
        end

        function z = mtimes(x, y)
            if isnumeric(x) && ~isscalar(x)
                P = max(x, 0); N = min(x, 0);
                z = DualInterval(x * y.v, P*y.lo + N*y.hi, P*y.hi + N*y.lo);
            elseif length(x) == 1 || length(y) == 1
                z = times(x, y);
            else
                error('No derivative rule for this product');
            end
        end

        function z = rdivide(x, y)
            if isnumeric(y)
                z = times(x, 1 ./ y);
            else
                r = interval(1, 1) ./ y.v;
                z = times(x, chain(y, r, -(r .* r)));
            end
        end

        function z = mrdivide(x, y)
            if length(y) ~= 1
                error('No derivative rule for this quotient');
            end
            z = rdivide(x, y);
        end

        function z = power(x, k)
            if ~isnumeric(k) || ~isscalar(k) || k ~= round(k) || k < 1
                error('Powers need a positive integer exponent');
            end
            if k == 1
                z = x;
            else
                z = chain(x, x.v .^ k, k * (x.v .^ (k - 1)));
            end
        end

        function z = mpower(x, k)
            if length(x) ~= 1
                error('No derivative rule for a matrix power');
            end
            z = power(x, k);
        end

        function y = sin(x),  y = chain(x, sin(x.v), cos(x.v)); end
        function y = cos(x),  y = chain(x, cos(x.v), -sin(x.v)); end
        function y = exp(x),  y = chain(x, exp(x.v), exp(x.v)); end
        function y = log(x),  y = chain(x, log(x.v), interval(1, 1) ./ x.v); end
        function y = sqrt(x), y = chain(x, sqrt(x.v), interval(0.5, 0.5) ./ sqrt(x.v)); end
        function y = tanh(x)
            t = tanh(x.v);
            y = chain(x, t, 1 - t .^ 2);
        end

        function y = sum(x, dim)
            if nargin < 2 || isequal(dim, 1)
                y = ones(1, size(x.lo, 1)) * x;
            elseif isequal(dim, 2)
                y = x;                                % the rows have one entry
            else
                error('No derivative rule for this sum');
            end
        end

        function z = vertcat(varargin)
            n = [];
            for i = 1:nargin
                if isa(varargin{i}, 'DualInterval'), n = size(varargin{i}.lo, 2); end
            end
            l = []; u = []; dl = zeros(0, n); du = dl;
            for i = 1:nargin
                x = DualInterval.lift(varargin{i}, n);
                l = [l; infimum(x.v)]; u = [u; supremum(x.v)]; %#ok<AGROW>
                dl = [dl; x.lo]; du = [du; x.hi]; %#ok<AGROW>
            end
            z = DualInterval(interval(l, u), dl, du);
        end

        function z = horzcat(varargin)
            if nargin > 1
                error('A DualInterval is a column vector');
            end
            z = varargin{1};
        end

        % These would build an array of objects or return x unchanged
        function transpose(~),    DualInterval.refuse('transpose'); end
        function ctranspose(~),   DualInterval.refuse('transpose'); end
        function cat(varargin),   DualInterval.refuse('cat'); end
        function repmat(varargin),  DualInterval.refuse('repmat'); end
        function reshape(varargin), DualInterval.refuse('reshape'); end
        function permute(varargin), DualInterval.refuse('permute'); end

    end

    methods (Access = private)

        function y = chain(x, v, d)
            % Function with values v and derivative d
            [a, b] = DualInterval.scale(d, x.lo, x.hi);
            y = DualInterval(v, a, b);
        end

    end

    methods (Static, Access = private)

        function refuse(name)
            error('No derivative rule for %s', name);
        end

        function x = lift(x, n)
            % A number or an interval as a constant
            if ~isa(x, 'DualInterval')
                if size(x, 2) ~= 1
                    error('No derivative rule for a row vector or a matrix here');
                end
                if isnumeric(x), x = interval(x(:), x(:)); end
                m = numel(infimum(x));
                x = DualInterval(x, zeros(m, n), zeros(m, n));
            end
        end

        function [x, y] = pair(x, y)
            if isa(x, 'DualInterval'), n = size(x.lo, 2); else, n = size(y.lo, 2); end
            x = DualInterval.lift(x, n); y = DualInterval.lift(y, n);
        end

        function w = pick(v, i)
            l = infimum(v); u = supremum(v);
            w = interval(l(i), u(i));
        end

        function [a, b] = scale(s, lo, hi)
            % Rows of [lo, hi] times the entries of the interval vector s
            l = infimum(s); u = supremum(s);
            p = cat(3, l .* lo, l .* hi, u .* lo, u .* hi);
            p(isnan(p)) = 0;                          % 0 * inf
            a = min(p, [], 3); b = max(p, [], 3);
        end

    end

end
