classdef NNEnclosure
    % NNEnclosure - certified bounds on the value and the gradient of a network
    %
    % One forward pass over a box lb <= x <= ub carries an interval for the
    % activations and an interval matrix for their derivatives with respect to the
    % input. After every layer the activations are intersected with the mean-value
    % form f(c) + J*(x - c), whose error shrinks quadratically with the box.
    %
    % Derivatives along given directions v are propagated as such, in affine
    % arithmetic. At a kink of a ReLU or of an order-1 spline the components of the
    % gradient jump together. Bounding J first and multiplying by v afterwards
    % loses that, no matter how small the box is.
    %
    % Supported: sequential networks of FullyConnectedLayer, ReluLayer,
    % LeakyReluLayer, TanhLayer, SigmoidLayer, SiLULayer and KANLayer.
    %
    % Example
    %   B = NNEnclosure(net).bounds(lb, ub);     % B.lb, B.ub, B.jacLb, B.jacUb
    %
    % See also NeuralCBF, KANSpline

    properties (SetAccess = private)
        nIn = 0;
        nOut = 0;
    end

    properties (Access = private)
        steps = {};      % one struct per layer
    end

    properties (Constant, Hidden)
        ROUND = 1e-13;   % relative padding against rounding errors
    end

    methods

        function obj = NNEnclosure(net)
            % @net: NN object
            if ~isa(net, 'NN')
                error('Expected an NN object, got %s', class(net));
            end
            NNEnclosure.requireSequential(net);
            for i = 1:numel(net.Layers)
                L = net.Layers{i};
                s = struct('type', '', 'W', [], 'b', [], 'gamma', 0, 'spline', []);
                size_ = [];
                switch class(L)
                    case 'FullyConnectedLayer'
                        if ~isempty(L.weightPerturb)
                            error('Weight perturbations are not supported here');
                        end
                        s.type = 'linear';
                        s.W = double(L.Weights); s.b = double(L.Bias);
                        size_ = size(s.W);
                    case 'KANLayer'
                        s.type = 'kan'; s.spline = L.Spline;
                        size_ = [L.OutputSize, L.InputSize];
                    case 'ReluLayer'
                        s.type = 'relu';
                    case 'LeakyReluLayer'
                        s.type = 'relu'; s.gamma = double(L.gamma);
                    case 'TanhLayer'
                        s.type = 'tanh';
                    case 'SigmoidLayer'
                        s.type = 'sigmoid';
                    case 'SiLULayer'
                        s.type = 'silu';
                    otherwise
                        if NNEnclosure.isIdentity(L)
                            continue
                        end
                        error(['No value and gradient bounds for %s. Supported: ' ...
                            'FullyConnectedLayer, ReluLayer, LeakyReluLayer, TanhLayer, ' ...
                            'SigmoidLayer, SiLULayer and KANLayer'], class(L));
                end
                if ~isempty(size_)
                    if obj.nIn == 0
                        obj.nIn = size_(2);
                    elseif obj.nOut ~= size_(2)
                        error('Layer %d expects %d inputs and gets %d', i, size_(2), obj.nOut);
                    end
                    obj.nOut = size_(1);
                end
                obj.steps{end + 1} = s;
            end
            if obj.nIn == 0
                error('The network has no layer with weights');
            end
        end

        function [y, J] = valueAndJacobian(obj, X)
            % Concrete values at the points X (nIn x N): y is nOut x N and J is
            % nOut x nIn x N. At a kink J is the derivative from one side.
            N = size(X, 2);
            y = X;
            if nargout > 1
                J = repmat(eye(obj.nIn), [1 1 N]);
            end
            for i = 1:numel(obj.steps)
                s = obj.steps{i};
                m = size(y, 1);
                switch s.type
                    case 'linear'
                        if nargout > 1
                            J = reshape(s.W * reshape(J, m, []), [], obj.nIn, N);
                        end
                        y = s.W * y + s.b;
                    case 'kan'
                        if nargout > 1
                            d = s.spline.slopes(y);
                            K = zeros(s.spline.nOut, obj.nIn, N);
                            for j = 1:N
                                K(:, :, j) = d(:, :, j) * J(:, :, j);
                            end
                            J = K;
                        end
                        y = s.spline.forward(y);
                    otherwise
                        if nargout > 1
                            J = reshape(NNEnclosure.slope(s, y), m, 1, N) .* J;
                        end
                        y = NNEnclosure.value(s, y);
                end
            end
        end

        function B = bounds(obj, lb, ub, V)
            % Bounds over the box lb <= x <= ub (nIn x 1 each)
            % @V: optional nIn x k matrix of directions
            % @B: struct with
            %     lb, ub          nOut x 1    values
            %     jacLb, jacUb    nOut x nIn  Jacobian
            %     dirLb, dirUb    nOut x k    Jacobian times V
            if nargin < 4
                V = zeros(obj.nIn, 0);
            end
            n = obj.nIn; k = size(V, 2);
            z = 0.5 * (lb + ub);                      % value at the centre
            r = max(ub - z, z - lb);                  % radius around the rounded centre
            a = lb; b = ub;
            Jl = [eye(n), V]; Ju = Jl;                % derivatives, then directions
            c = V; R = zeros(n, k); G = zeros(n, k, 0);  % J*V = c + G*e +- R, |e| <= 1
            for i = 1:numel(obj.steps)
                s = obj.steps{i};
                bound = max(abs(Jl(:, n+1:end)), abs(Ju(:, n+1:end)));
                switch s.type
                    case 'linear'
                        P = max(s.W, 0); M = min(s.W, 0);
                        size_ = abs(s.W) * max(abs(a), abs(b)) + abs(s.b);
                        a2 = P * a + M * b + s.b; b = P * b + M * a + s.b; a = a2;
                        z = s.W * z + s.b;
                        J2 = P * Jl + M * Ju; Ju = P * Ju + M * Jl; Jl = J2;
                        c = s.W * c; R = abs(s.W) * R; G = NNEnclosure.times3(s.W, G);
                    case 'kan'
                        [dl, du] = s.spline.derivativeRange(a, b);
                        [mid, rad, half, shared] = NNEnclosure.edgeSlopes(s.spline, a, b, dl, du);
                        rest = sum(abs(G), 3) + R;
                        dev = min(abs(c) + rest, bound);
                        % input p of an order-1 spline is on one side of its knot
                        % for all edges at once: one symbol for all of them
                        p = find(shared);
                        new = zeros(s.spline.nOut, k, numel(p));
                        for j = 1:numel(p)
                            new(:, :, j) = half(:, p(j)) * c(p(j), :);
                        end
                        R = abs(mid) * R + rad * dev + abs(half) * rest;
                        G = cat(3, NNEnclosure.times3(mid, G), new);
                        c = mid * c;
                        [vl, vu] = s.spline.range(a, b);
                        size_ = sum(max(abs(vl), abs(vu)), 2);
                        a = sum(vl, 2); b = sum(vu, 2);
                        z = s.spline.forward(z);
                        [Jl, Ju] = NNEnclosure.intervalProduct(dl, du, Jl, Ju);
                    otherwise
                        [dl, du] = NNEnclosure.slopeRange(s, a, b);
                        mid = 0.5 * (dl + du); rad = 0.5 * (du - dl);
                        err = rad .* min(abs(c) + sum(abs(G), 3) + R, bound);
                        c = mid .* c; R = abs(mid) .* R; G = mid .* G;
                        if strcmp(s.type, 'relu')     % one symbol per open unit
                            u = find(any(err, 2));
                            new = zeros(numel(mid), k, numel(u));
                            for j = 1:numel(u)
                                new(u(j), :, j) = err(u(j), :);
                            end
                            G = cat(3, G, new);
                        else
                            R = R + err;
                        end
                        p4 = cat(3, dl .* Jl, dl .* Ju, du .* Jl, du .* Ju);
                        Jl = min(p4, [], 3); Ju = max(p4, [], 3);
                        [a, b] = NNEnclosure.valueRange(s, a, b);
                        z = NNEnclosure.value(s, z);
                        size_ = max(abs(a), abs(b));
                end
                pad = obj.ROUND * (1 + size_);
                a = a - pad; b = b + pad;
                jpad = obj.ROUND * (1 + max(abs(Jl), abs(Ju)));
                Jl = Jl - jpad; Ju = Ju + jpad;
                rest = sum(abs(G), 3) + R;
                extra = obj.ROUND * (1 + abs(c) + rest);
                R = R + extra; rest = rest + extra;
                d = n+1:n+k;
                Jl(:, d) = max(Jl(:, d), c - rest);
                Ju(:, d) = min(Ju(:, d), c + rest);
                dev = max(abs(Jl(:, 1:n)), abs(Ju(:, 1:n))) * r + pad;
                a = max(a, z - dev); b = min(b, z + dev);
            end
            B = struct('lb', a, 'ub', b, 'jacLb', Jl(:, 1:n), 'jacUb', Ju(:, 1:n), ...
                'dirLb', Jl(:, n+1:end), 'dirUb', Ju(:, n+1:end));
        end

    end

    methods (Static, Access = private) % network structure

        function requireSequential(net)
            C = net.Connections;
            if isempty(C)
                return
            end
            n = numel(net.Layers);
            ok = height(C) == n - 1;
            for i = 1:n - 1
                ok = ok && strcmp(string(C.Source(i)), net.Layers{i}.Name) ...
                    && strcmp(string(C.Destination(i)), net.Layers{i+1}.Name);
            end
            if ~ok
                error('Only sequential networks are supported, without skip connections');
            end
        end

        function bool = isIdentity(L)
            bool = (isa(L, 'PlaceholderLayer') && ~L.isActiveOp()) || isa(L, 'FlattenLayer') ...
                || (isa(L, 'FeatureInputLayer') && strcmp(L.Normalization, 'none'));
        end

    end

    methods (Static, Access = private) % activation functions

        function y = value(s, x)
            switch s.type
                case 'relu',    y = max(x, 0) + s.gamma * min(x, 0);
                case 'tanh',    y = tanh(x);
                case 'sigmoid', y = 0.5 * (1 + tanh(0.5 * x));
                case 'silu',    y = x .* (0.5 * (1 + tanh(0.5 * x)));
            end
        end

        function d = slope(s, x)
            switch s.type
                case 'relu',    d = (x > 0) + s.gamma * (x <= 0);
                case 'tanh',    d = 1 - tanh(x).^2;
                case 'sigmoid', y = 0.5 * (1 + tanh(0.5 * x)); d = y .* (1 - y);
                case 'silu',    y = 0.5 * (1 + tanh(0.5 * x)); d = y .* (1 + x .* (1 - y));
            end
        end

        function [lo, hi] = valueRange(s, a, b)
            fa = NNEnclosure.value(s, a); fb = NNEnclosure.value(s, b);
            lo = min(fa, fb); hi = max(fa, fb);
            if strcmp(s.type, 'relu') && s.gamma < 0
                cross = a < 0 & b > 0;
                lo(cross) = 0;
            elseif strcmp(s.type, 'silu')             % silu has one minimum
                t = -1.278464542761074;
                in = a <= t & b >= t;
                lo(in) = NNEnclosure.value(s, t) - 1e-15;
            end
        end

        function [lo, hi] = slopeRange(s, a, b)
            % Range of the derivative; at a kink it includes both sides
            switch s.type
                case 'relu'
                    left = ones(size(a)); left(a < 0) = s.gamma;
                    right = s.gamma * ones(size(b)); right(b > 0) = 1;
                    lo = min(left, right); hi = max(left, right);
                case {'tanh', 'sigmoid'}              % even, decreasing in |x|
                    near = min(abs(a), abs(b));
                    near(a <= 0 & b >= 0) = 0;
                    lo = NNEnclosure.slope(s, max(abs(a), abs(b)));
                    hi = NNEnclosure.slope(s, near);
                case 'silu'                           % extremes at +-t
                    t = 2.3993572805154677;
                    da = NNEnclosure.slope(s, a); db = NNEnclosure.slope(s, b);
                    lo = min(da, db); hi = max(da, db);
                    lo(a <= -t & b >= -t) = NNEnclosure.slope(s, -t) - 1e-15;
                    hi(a <= t & b >= t) = NNEnclosure.slope(s, t) + 1e-15;
            end
        end

        function [mid, rad, half, shared] = edgeSlopes(sp, a, b, dl, du)
            % The slope of edge (q,p) is mid + e_p*half +- rad with |e_p| <= 1
            mid = 0.5 * (dl + du); rad = 0.5 * (du - dl);
            half = zeros(size(mid));
            [left, right, shared] = sp.slopesAtKnot(a, b);
            for p = find(shared)
                mid(:, p) = 0.5 * (left(:, p) + right(:, p));
                half(:, p) = 0.5 * (right(:, p) - left(:, p));
                rad(:, p) = 0;
                if ~isempty(sp.base)                  % silu' on top of both slopes
                    [lo, hi] = NNEnclosure.slopeRange(struct('type', 'silu'), a(p), b(p));
                    mid(:, p) = mid(:, p) + sp.base(:, p) * 0.5 * (lo + hi);
                    rad(:, p) = abs(sp.base(:, p)) * 0.5 * (hi - lo);
                end
            end
        end

    end

    methods (Static, Access = private) % matrix helpers

        function H = times3(W, G)
            H = reshape(W * reshape(G, size(G, 1), []), size(W, 1), size(G, 2), size(G, 3));
        end

        function [lo, hi] = intervalProduct(Al, Au, Bl, Bu)
            % Interval matrix product [Al, Au] * [Bl, Bu]
            lo = zeros(size(Al, 1), size(Bl, 2)); hi = lo;
            for p = 1:size(Al, 2)
                t = cat(3, Al(:, p) * Bl(p, :), Al(:, p) * Bu(p, :), ...
                    Au(:, p) * Bl(p, :), Au(:, p) * Bu(p, :));
                lo = lo + min(t, [], 3); hi = hi + max(t, [], 3);
            end
        end

    end

end
