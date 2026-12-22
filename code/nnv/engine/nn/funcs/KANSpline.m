classdef KANSpline
    % KANSpline - the edge functions of a KAN layer, with certified bounds
    %
    % Edge (q,p) of a Kolmogorov-Arnold layer is
    %
    %       phi_qp(x) = w_qp * silu(x) + sum_i c_qpi * B_i(x)
    %
    % with B-splines B_i of order k on the knots of input p. The spline part is
    % zero outside the knots. All reachability methods of KANLayer and the
    % gradient bounds of NNEnclosure ask this class one question: how far can
    % phi(x) - s*x go on an interval, for a given slope s?
    %
    % How a bound is certified: between two knots phi is a polynomial plus
    % w*silu(x). The piece is sampled at equal steps h. If |phi''| <= M there, phi
    % differs from its linear interpolation by at most M*h^2/8, so the extreme
    % samples moved by that margin bound phi. Subtracting s*x does not change
    % phi'', hence the same margins serve every slope. No root finding is
    % involved, which could miss a root. An affine piece has M = 0 and its bound
    % is exact.
    %
    % Reference: B. Wooding and T. T. Johnson, "Formal Verification of
    % Kolmogorov-Arnold Networks", ICLR 2027.

    properties (SetAccess = private)
        nIn = 0;        % number of inputs, P
        nOut = 0;       % number of outputs, Q
        order = 0;      % spline order, k
        knots = [];     % P x K, strictly increasing along each row
        base = [];      % Q x P weights of the SiLU branch, or []
        poly = {};      % poly{p}: Q x cells x (k+1), powers of x - left knot
    end

    properties (Constant, Hidden)
        STEPS = 32;          % samples per knot cell
        SILU_STEP = 0.05;    % longest step where only the SiLU branch is left
        SILU_D3 = 0.52;      % bound of |silu'''|
        ROUND = 8 * eps;     % relative padding of relaxed bounds
    end

    methods % construction and evaluation

        function obj = KANSpline(coef, knots, order, base)
            % @coef: Q x P x (K - order - 1) B-spline coefficients
            % @knots: P x K knot vectors, extension knots included
            % @order: spline order (1 = piecewise linear, 3 = cubic)
            % @base: Q x P weights of the SiLU branch, or []
            obj.nOut = size(coef, 1);
            obj.nIn = size(coef, 2);
            obj.order = double(order);
            obj.knots = double(knots);
            obj.base = double(base);
            obj.poly = cell(1, obj.nIn);
            for p = 1:obj.nIn
                c = reshape(double(coef(:, p, :)), obj.nOut, []);
                obj.poly{p} = KANSpline.toPolynomials(c, obj.knots(p, :), obj.order);
            end
        end

        function bool = isPiecewiseAffine(obj)
            % true if every edge is piecewise affine, so exact analysis is possible
            bool = isempty(obj.base);
            for p = 1:obj.nIn
                bool = bool && ~any(any(any(obj.poly{p}(:, :, 3:end) ~= 0)));
            end
        end

        function bool = isFinite(obj)
            % false if a coefficient, knot or weight is NaN or infinite
            bool = all(isfinite([obj.knots(:); obj.base(:)])) && ...
                all(cellfun(@(c) all(isfinite(c(:))), obj.poly));
        end

        function y = forward(obj, X)
            % Layer output, X is P x N and y is Q x N
            y = zeros(obj.nOut, size(X, 2));
            for p = 1:obj.nIn
                y = y + obj.edge(p, X(p, :), 0);
            end
        end

        function phi = edges(obj, x)
            % All edges at one point x (P x 1), as a Q x P matrix
            phi = zeros(obj.nOut, obj.nIn);
            for p = 1:obj.nIn
                phi(:, p) = obj.edge(p, x(p), 0);
            end
        end

        function d = slopes(obj, X)
            % Derivatives of all edges at the points X (P x N), as Q x P x N.
            % At a knot of an order-1 spline: the derivative from the right.
            d = zeros(obj.nOut, obj.nIn, size(X, 2));
            for p = 1:obj.nIn
                d(:, p, :) = obj.edge(p, X(p, :), 1);
            end
        end

    end

    methods % certified bounds

        function [lo, hi] = range(obj, lb, ub)
            % Certified range of every edge on lb <= x <= ub, Q x P each
            [lo, hi] = obj.extremes(lb, ub, 0, []);
        end

        function [lo, hi] = derivativeRange(obj, lb, ub)
            % Certified range of the derivative of every edge. At a knot of an
            % order-1 spline the slope jumps. Both slopes are included if the knot
            % is inside the interval or if lb(p) == ub(p) is the knot. If a wider
            % interval ends at the knot, only its slope from inside is included, so
            % that splitting a box at a knot separates the two slopes.
            [lo, hi] = obj.extremes(lb, ub, 1, []);
        end

        function [slope, offLo, offHi, lo, hi] = relax(obj, lb, ub)
            % Two parallel lines around every edge, Q x P each:
            %
            %   slope*x + offLo <= phi(x) <= slope*x + offHi,  lo <= phi(x) <= hi
            %
            % An edge that is affine on the interval has offLo == offHi exactly.
            [lo, hi] = obj.range(lb, ub);
            slope = zeros(obj.nOut, obj.nIn);
            wide = find(ub(:) > lb(:))';
            if ~isempty(wide)
                chord = (obj.edges(ub) - obj.edges(lb)) ./ (ub(:) - lb(:))';
                slope(:, wide) = chord(:, wide);
                slope(~isfinite(slope)) = 0;          % any slope is sound
            end
            affine = false(obj.nOut, obj.nIn);
            intercept = zeros(obj.nOut, obj.nIn);
            for p = 1:obj.nIn
                pieces = obj.pieces(p, lb(p), ub(p));
                if ~isempty(obj.base) || size(pieces, 1) > 1
                    continue
                end
                g = pieces(1, 1);
                if g == 0                             % beyond the knots: zero
                    affine(:, p) = true;
                    slope(:, p) = 0;
                    continue
                end
                c = reshape(obj.poly{p}(:, g, :), obj.nOut, []);
                is = ~any(c(:, 3:end) ~= 0, 2);
                a1 = KANSpline.column(c, 2);
                affine(:, p) = is;
                slope(is, p) = a1(is);
                intercept(is, p) = c(is, 1) - a1(is) * obj.knots(p, g);
            end
            [offLo, offHi] = obj.extremes(lb, ub, 0, slope);
            offLo(affine) = intercept(affine);
            offHi(affine) = intercept(affine);
        end

        function [slope, offLo, offHi] = relaxDerivative(obj, lb, ub)
            % Two parallel lines around the derivative of every edge:
            %   slope*x + offLo <= phi'(x) <= slope*x + offHi
            slope = zeros(obj.nOut, obj.nIn);
            if any(ub(:) > lb(:))
                slope = (obj.slopes(ub(:)) - obj.slopes(lb(:))) ./ (ub(:) - lb(:))';
                slope(~isfinite(slope)) = 0;          % any slope is sound
            end
            [offLo, offHi] = obj.extremes(lb, ub, 1, slope);
        end

        function [left, right, shared] = slopesAtKnot(obj, lb, ub)
            % Spline slopes on both sides of a knot, for order-1 splines.
            % shared(p) is true if exactly one knot lies inside [lb(p), ub(p)].
            left = zeros(obj.nOut, obj.nIn); right = left;
            shared = false(1, obj.nIn);
            if obj.order ~= 1
                return
            end
            for p = 1:obj.nIn
                g = obj.pieces(p, lb(p), ub(p));
                shared(p) = size(g, 1) == 2;
                if shared(p)
                    left(:, p) = obj.cellSlope(p, g(1, 1));
                    right(:, p) = obj.cellSlope(p, g(2, 1));
                end
            end
        end

        function rows = pieces(obj, p, a, b, bothSides)
            % Overlaps of [a, b] with the knot cells of input p, one row
            % [cell, from, to] each. Cell 0 is the outside, where the spline is
            % zero. A point gets one row, or two if it is a knot and bothSides is
            % true.
            t = [-inf obj.knots(p, :) inf];
            from = max(t(1:end-1), a);
            to = min(t(2:end), b);
            if a < b
                hit = find(to > from);
            else
                hit = find(to >= from);
                if nargin < 5 || ~bothSides
                    hit = hit(1);                     % the spline is continuous
                end
            end
            cells = hit - 1;
            cells(cells == size(obj.knots, 2)) = 0;
            rows = [cells(:), reshape(from(hit), [], 1), reshape(to(hit), [], 1)];
        end

    end

    methods (Access = private)

        function s = cellSlope(obj, p, g)
            if g == 0
                s = zeros(obj.nOut, 1);
            else
                s = obj.poly{p}(:, g, 2);
            end
        end

        function v = edge(obj, p, x, order)
            % All edges leaving input p at the points x (1 x N), Q x N
            t = obj.knots(p, :);
            v = zeros(obj.nOut, numel(x));
            inside = x >= t(1) & x <= t(end);
            for g = 1:numel(t) - 1
                here = inside & x >= t(g) & (x < t(g + 1) | g == numel(t) - 1);
                if any(here)
                    c = KANSpline.derive(reshape(obj.poly{p}(:, g, :), obj.nOut, []), order);
                    v(:, here) = KANSpline.horner(c, x(here) - t(g));
                end
            end
            if ~isempty(obj.base)
                v = v + obj.base(:, p) * KANSpline.silu(x, order);
            end
        end

        function [lo, hi] = extremes(obj, lb, ub, order, slope)
            % Certified minimum and maximum of phi - slope*x, or of phi' (order 1)
            lb = double(lb(:)); ub = double(ub(:));
            if numel(lb) ~= obj.nIn || numel(ub) ~= obj.nIn
                error('Expected bounds for %d inputs', obj.nIn);
            end
            if ~all(isfinite([lb; ub])) || any(lb > ub)
                error('KAN input bounds must be finite and ordered');
            end
            lo = inf(obj.nOut, obj.nIn); hi = -lo;
            for p = 1:obj.nIn
                rows = obj.pieces(p, lb(p), ub(p), order == 1);
                for i = 1:size(rows, 1)
                    [x, v, pad] = obj.samples(p, rows(i, 1), rows(i, 2), rows(i, 3), order);
                    if ~isempty(slope)
                        v = v - slope(:, p) * x;
                    end
                    lo(:, p) = min(lo(:, p), min(v - pad, [], 2));
                    hi(:, p) = max(hi(:, p), max(v + pad, [], 2));
                end
            end
        end

        function [x, v, pad] = samples(obj, p, g, a, b, order)
            % Samples of one piece and the margin that makes them certified
            c = zeros(obj.nOut, 1); left = 0;
            if g > 0
                c = KANSpline.derive(reshape(obj.poly{p}(:, g, :), obj.nOut, []), order);
                left = obj.knots(p, g);
            end
            hasBase = ~isempty(obj.base);
            if size(c, 2) <= 2 && ~hasBase            % affine: the ends are enough
                x = [a b];
                v = KANSpline.horner(c, x - left);
                pad = 0;
                return
            end
            m = obj.STEPS;
            if hasBase
                m = max(m, min(2048, ceil((b - a) / obj.SILU_STEP)));
            end
            s = (0:m) / m;
            x = a * (1 - s) + b * s;
            v = KANSpline.horner(c, x - left);
            % |phi''| on each step
            M = zeros(obj.nOut, m);
            if size(c, 2) > 2
                c2 = KANSpline.derive(c, 2);
                if size(c2, 2) <= 2                   % linear: extreme at the ends
                    M = M + max(abs(KANSpline.horner(c2, [a b] - left)), [], 2);
                else
                    M = M + KANSpline.horner(abs(c2), max(abs([a b] - left)));
                end
            end
            if hasBase
                v = v + obj.base(:, p) * KANSpline.silu(x, order);
                if order == 1
                    M = M + abs(obj.base(:, p)) * obj.SILU_D3;
                else
                    near = min(abs(x(1:end-1)), abs(x(2:end)));
                    near(x(1:end-1) <= 0 & x(2:end) >= 0) = 0;
                    M = M + abs(obj.base(:, p)) * KANSpline.siluCurvature(near);
                end
            end
            margin = M * ((b - a) / m)^2 / 8;
            z = zeros(obj.nOut, 1);
            pad = max([margin z], [z margin]);        % a sample ends two steps
            pad = pad * (1 + obj.ROUND) + obj.ROUND * (1 + max(abs(v), [], 2));
        end

    end

    methods (Static, Access = private)

        function poly = toPolynomials(c, t, k)
            % Taylor coefficients of a spline at the left knot of every cell.
            % The derivative of a spline of order d has order d-1 and coefficients
            % d*(c_i - c_{i-1})/(t_{i+d} - t_i): apply that rule k times and
            % evaluate at the left ends. No linear system has to be solved.
            Q = size(c, 1); cells = numel(t) - 1;
            poly = zeros(Q, cells, k + 1);
            factorial_j = 1;
            for j = 0:k
                d = k - j;
                poly(:, :, j + 1) = KANSpline.leftValues(c, t, d) / factorial_j;
                if d == 0
                    break
                end
                z = zeros(Q, 1);
                c = d * diff([z c z], 1, 2) ./ (t(d+1:end) - t(1:end-d));
                factorial_j = factorial_j * (j + 1);
            end
        end

        function v = leftValues(c, t, d)
            % Value of a spline of order d at the left end of every cell, by the
            % Cox-de Boor recursion
            cells = numel(t) - 1;
            B = eye(cells);                           % B(g, i): basis i on cell g
            x = t(1:end-1)';
            for e = 1:d
                left = (x - t(1:end-e-1)) ./ (t(e+1:end-1) - t(1:end-e-1));
                right = (t(e+2:end) - x) ./ (t(e+2:end) - t(2:end-e));
                B = left .* B(:, 1:end-1) + right .* B(:, 2:end);
            end
            v = c * B';
        end

        function c = derive(c, times)
            % Coefficients of the derivative of polynomials, one per row
            for i = 1:times
                if size(c, 2) == 1
                    c = 0 * c;
                else
                    c = c(:, 2:end) .* (1:size(c, 2) - 1);
                end
            end
        end

        function v = horner(c, s)
            v = c(:, end) * ones(1, numel(s));
            for j = size(c, 2) - 1:-1:1
                v = v .* s + c(:, j);
            end
        end

        function v = column(c, j)
            if size(c, 2) >= j
                v = c(:, j);
            else
                v = zeros(size(c, 1), 1);
            end
        end

        function v = silu(x, order)
            if order == 1
                v = SiLU.gradient(x);
            else
                v = SiLU.evaluate(x);
            end
        end

        function M = siluCurvature(x)
            % Decreasing upper bound of |silu''| beyond |x|:
            % silu''(x) = (2 - x*tanh(x/2)) / (4*cosh(x/2)^2)
            x = min(abs(x), 200);
            M = max(2, x) ./ (4 * cosh(x / 2).^2);
        end

    end

end
