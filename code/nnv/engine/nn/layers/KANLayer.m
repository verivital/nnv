classdef KANLayer < handle
    % KANLayer - Kolmogorov-Arnold layer
    %
    % A KAN layer has a learned univariate function on every edge and a plain sum
    % at every node:
    %
    %   y_q = sum_p phi_qp(x_p),   phi_qp(x) = w_qp*silu(x) + sum_i c_qpi*B_i(x)
    %
    % where B_i are the B-splines of order k on a grid of G cells, extended by k
    % knots on each side. The spline is zero outside the extended grid.
    %
    % Reachability
    %   'exact-star'  Splits the inputs at the knots. If the layer is piecewise
    %                 affine (order 1, no SiLU branch), the union of the output
    %                 stars is the exact image. Otherwise every edge is relaxed
    %                 inside its cell, which is sound but not exact.
    %   'approx-star' One output star, with every edge relaxed over the range of
    %                 its input. Set SplitKnots = true to split at the knots first.
    %   'relax-star', 'abs-dom'   As 'approx-star', with input ranges estimated
    %                 without LPs.
    %   'approx-zono' Chord slopes, and one new generator per output.
    %
    % All edges that leave an input read the same number and have their knots at
    % the same places, so splitting resolves them together: the number of stars
    % depends on the input width and the grid, not on the output width.
    %
    % Example
    %   L = KANLayer(coefs, grid, 3, baseWeights);
    %   net = NN({L});
    %   R = net.reach(Star(lb, ub), struct('reachMethod', 'approx-star'));
    %
    % See also load_KAN_from_mat, KANSpline, NeuralCBF
    %
    % Reference: B. Wooding and T. T. Johnson, "Formal Verification of
    % Kolmogorov-Arnold Networks", ICLR 2027.

    properties
        Name = 'kan_layer';
        InputSize = 0;
        OutputSize = 0;
        NumInputs = 1;
        InputNames = {'in'};
        NumOutputs = 1;
        OutputNames = {'out'};

        SplitKnots = [];   % true/false, or [] = split for 'exact-star' only
        MaxStars = [];     % most stars one input star may become, [] = automatic
        Tighten = [];      % true: bound each relaxed edge by its own range, at the
                           % price of one variable per edge. [] = small layers only
    end

    properties (SetAccess = private)
        Coefs = [];        % OutputSize x InputSize x (G + k)
        Grid = [];         % InputSize x (G + 2k + 1) knots, extension included
        SplineOrder = 0;   % k: 1 = piecewise linear, 3 = cubic
        BaseWeights = [];  % OutputSize x InputSize weights of silu, [] = no branch
        Spline = [];       % KANSpline built from the parameters
    end

    properties (Constant, Hidden)
        MAX_STARS = 4096;      % automatic budget when splitting is not exact
        TIGHTEN_LIMIT = 256;   % automatic Tighten up to this many relaxed edges
        LP_SLACK = 1e-9;       % LP optima are trusted to this accuracy
    end

    methods % constructor and evaluation

        function obj = KANLayer(varargin)
            % KANLayer(coefs, grid, order)
            % KANLayer(coefs, grid, order, baseWeights)
            % KANLayer(name, ...)
            args = varargin;
            if ~isempty(args) && (ischar(args{1}) || isa(args{1}, 'string'))
                obj.Name = char(args{1});
                args = args(2:end);
            end
            if isempty(args)
                return
            end
            if numel(args) < 3 || numel(args) > 4
                error('Use KANLayer([name,] coefs, grid, order [, baseWeights])');
            end
            base = [];
            if numel(args) == 4
                base = args{4};
            end
            obj.setParameters(args{1}, args{2}, args{3}, base);
        end

        function y = evaluate(obj, x)
            % @x: vector with InputSize entries of any shape, or an
            %     InputSize x N matrix of N points
            % @y: OutputSize x 1, or OutputSize x N
            if numel(x) == obj.InputSize
                x = x(:);
            elseif size(x, 1) ~= obj.InputSize || ~ismatrix(x)
                error('KANLayer expects %d inputs', obj.InputSize);
            end
            y = cast(obj.Spline.forward(double(x)), class(x));
        end

        function bool = isPiecewiseAffine(obj)
            % true if 'exact-star' is exact for this layer
            bool = obj.Spline.isPiecewiseAffine();
        end

    end

    methods % reachability

        function images = reach(varargin)
            % images = reach(obj, in_images, method, option, relaxFactor, dis_opt, lp_solver)
            % @in_images: array of Star, ImageStar, Zono or ImageZono
            % @method: see the class description
            % @option: 'parallel', 'single' or []
            % @lp_solver: 'linprog' (default), 'glpk' or 'gurobi'
            if nargin < 3 || nargin > 7
                error('Invalid number of input arguments, should be between 3 and 7');
            end
            args = {[], [], [], [], 0, [], 'linprog'};
            args(1:nargin) = varargin;
            [obj, in_images, method, option, ~, ~, lp_solver] = args{:};
            if ~isempty(option) && ~any(strcmp(option, {'single', 'parallel'}))
                error('Unknown computation option');
            end

            if strcmp(method, 'approx-zono')
                step = @(I) obj.reach_zono(I);
            elseif any(strcmp(method, {'exact-star', 'approx-star', 'abs-dom'})) ...
                    || ~isempty(strfind(char(method), 'relax-star')) %#ok<STREMP>
                step = @(I) obj.reach_star_single_input(I, method, lp_solver);
            else
                error('Unsupported reachability method');
            end
            n = numel(in_images);
            out = cell(1, n);
            if strcmp(option, 'parallel') && n > 1
                parfor i = 1:n
                    out{i} = step(in_images(i)); %#ok<PFBNS>
                end
            else
                for i = 1:n
                    out{i} = step(in_images(i));
                end
            end
            images = [out{:}];
        end

        function images = reach_star_single_input(obj, in_image, method, lp_solver)
            % @in_image: a Star or ImageStar
            % @images: array of Star
            if nargin < 4
                lp_solver = 'linprog';
            end
            if isa(in_image, 'ImageStar')
                in_image = in_image.toStar;
            elseif ~isa(in_image, 'Star')
                error('Input must be a Star or an ImageStar');
            end
            if in_image.dim ~= obj.InputSize
                error('KANLayer expects %d inputs, the set has %d', obj.InputSize, in_image.dim);
            end
            type = class(in_image.V);
            in_image = KANLayer.asDouble(in_image);

            exact = strcmp(method, 'exact-star') && obj.isPiecewiseAffine();
            split = exact || isequal(obj.SplitKnots, true) || ...
                (strcmp(method, 'exact-star') && isempty(obj.SplitKnots));
            useLP = any(strcmp(method, {'exact-star', 'approx-star'}));
            [lb, ub] = obj.inputRanges(in_image, lp_solver, useLP);
            leaves = {in_image, lb, ub};
            if split
                leaves = obj.splitAtKnots(leaves, exact, lp_solver, useLP);
            end
            out = cell(1, size(leaves, 1));
            for i = 1:numel(out)
                out{i} = obj.applyLines(leaves{i, :});
                if ~strcmp(type, 'double')
                    out{i} = out{i}.changeVarsPrecision(type);
                end
            end
            images = [out{:}];
        end

        function image = reach_zono(obj, in_image)
            % @in_image: a Zono or ImageZono
            if isa(in_image, 'ImageZono')
                in_image = in_image.toZono;
            elseif ~isa(in_image, 'Zono')
                error('Input must be a Zono or an ImageZono');
            end
            [lb, ub] = in_image.getBounds();
            [slope, offLo, offHi] = obj.Spline.relax(double(lb), double(ub));
            lo = sum(offLo, 2); hi = sum(offHi, 2);
            image = in_image.affineMap(cast(slope, class(in_image.V)), ...
                cast((lo + hi) / 2, class(in_image.V)));
            radius = diag((hi - lo) / 2);
            image = Zono(image.c, [image.V, cast(radius(:, hi > lo), class(image.V))]);
        end

    end

    methods % helper methods of the NNV layer interface

        function obj = toGPU(obj)
            % The spline analysis runs on the CPU, nothing to change
        end

        function obj = changeParamsPrecision(obj, precision)
            % Analysis always uses the double precision copy of the parameters
            if ~any(strcmp(precision, {'double', 'single'}))
                error('Parameter precision must be ''single'' or ''double''');
            end
            obj.setParameters(cast(obj.Coefs, char(precision)), cast(obj.Grid, char(precision)), ...
                obj.SplineOrder, cast(obj.BaseWeights, char(precision)));
        end

    end

    methods (Access = private)

        function setParameters(obj, coefs, grid, order, base)
            k = double(order);
            if ~isscalar(k) || k ~= round(k) || k < 1
                error('The spline order must be a positive integer');
            end
            [nOut, nIn, nBasis] = size(coefs);
            if size(grid, 1) ~= nIn || size(grid, 2) ~= nBasis + k + 1
                error(['The grid must have one row per input and one knot vector ' ...
                    'of %d entries (basis functions + order + 1), got %d x %d'], ...
                    nBasis + k + 1, size(grid, 1), size(grid, 2));
            end
            if any(any(diff(double(grid), 1, 2) <= 0))
                error('The knots of each input must be strictly increasing');
            end
            if ~isempty(base) && ~isequal(size(base), [nOut, nIn])
                error('The base weights must be %d x %d', nOut, nIn);
            end
            if ~all(isfinite(coefs(:))) || ~all(isfinite(grid(:))) || ~all(isfinite(base(:)))
                error('The parameters must be finite');
            end
            obj.InputSize = nIn;
            obj.OutputSize = nOut;
            obj.Coefs = coefs;
            obj.Grid = grid;
            obj.SplineOrder = k;
            obj.BaseWeights = base;
            obj.Spline = KANSpline(coefs, grid, k, base);
        end

        function [lb, ub] = inputRanges(obj, S, lp_solver, useLP)
            % Range of every input. LPs are solved only where the constraints
            % matter and a tighter range can change the result.
            if isempty(S.predicate_lb) || isempty(S.predicate_ub)
                % nothing to estimate from
                lb = zeros(S.dim, 1); ub = lb;
                for p = 1:S.dim
                    lb(p) = S.getMin(p, lp_solver);
                    ub(p) = max(lb(p), S.getMax(p, lp_solver));
                end
                return
            end
            [lb, ub] = S.estimateRanges();
            ub = max(lb, ub);
            if ~useLP || KANLayer.isBox(S)
                return
            end
            affine = obj.isPiecewiseAffine();
            for p = 1:obj.InputSize
                if lb(p) == ub(p) || (affine && size(obj.Spline.pieces(p, lb(p), ub(p)), 1) == 1)
                    continue
                end
                lb(p) = max(lb(p), S.getMin(p, lp_solver));
                ub(p) = max(lb(p), min(ub(p), S.getMax(p, lp_solver)));
            end
        end

        function leaves = splitAtKnots(obj, leaves, exact, lp_solver, useLP)
            % Split at the knots of one input after another. @leaves: cell array
            % with rows {star, lb, ub}. The range of an input is attained by the
            % star, which is convex, so every piece in it is reached and no
            % emptiness check is needed.
            limit = obj.MaxStars;
            if isempty(limit)
                limit = inf;
                if ~exact
                    limit = obj.MAX_STARS;
                end
            end
            for p = 1:obj.InputSize
                next = cell(0, 3);
                n = size(leaves, 1);
                for i = 1:n
                    [S, lb, ub] = leaves{i, :};
                    rows = obj.Spline.pieces(p, lb(p), ub(p));
                    if size(next, 1) + size(rows, 1) + n - i > limit
                        if exact
                            error(['Exact KAN reachability needs more than ' ...
                                'MaxStars = %d stars. Raise MaxStars, or use ' ...
                                'approx-star with SplitKnots = true.'], limit);
                        end
                        rows = rows(1, :);            % keep the star whole
                        rows(2:3) = [lb(p) ub(p)];
                    end
                    if size(rows, 1) == 1
                        next(end + 1, :) = {S, lb, ub}; %#ok<AGROW>
                        continue
                    end
                    for j = 1:size(rows, 1)
                        a = rows(j, 2); b = rows(j, 3);
                        cut = KANLayer.restrict(S, p, a, b, a > lb(p), b < ub(p));
                        l = lb; u = ub;
                        l(p) = a; u(p) = b;
                        if p < obj.InputSize && ~KANLayer.isBox(cut)
                            [l2, u2] = obj.inputRanges(cut, lp_solver, useLP);
                            l = max(l, l2);
                            u = max(l, min(u, u2));
                        end
                        next(end + 1, :) = {cut, l, u}; %#ok<AGROW>
                    end
                end
                leaves = next;
            end
        end

        function R = applyLines(obj, S, lb, ub)
            % Output star for one star whose inputs lie in [lb, ub]. An affine edge
            % joins the affine map. A relaxed edge adds the variable
            % delta = phi(x) - slope*x with offLo <= delta <= offHi.
            [slope, offLo, offHi, lo, hi] = obj.Spline.relax(lb, ub);
            relaxed = offLo ~= offHi;
            if ~any(relaxed(:))
                R = S.affineMap(slope, sum(offLo, 2));
                return
            end
            % An LP optimum may fall short of the true one by the solver tolerance
            pad = obj.LP_SLACK * (1 + max(abs(lb), abs(ub)));
            [s2, l2, h2, lo2, hi2] = obj.Spline.relax(lb - pad, ub + pad);
            slope(relaxed) = s2(relaxed); offLo(relaxed) = l2(relaxed);
            offHi(relaxed) = h2(relaxed); lo(relaxed) = lo2(relaxed); hi(relaxed) = hi2(relaxed);

            const = sum(offLo .* ~relaxed, 2);
            perEdge = obj.Tighten;
            if isempty(perEdge)
                perEdge = nnz(relaxed) <= obj.TIGHTEN_LIMIT;
            end
            if perEdge
                [q, p] = find(relaxed);
                k = find(relaxed);
                dLo = offLo(k); dHi = offHi(k);
            else
                % Only the sum of the variables of one output matters
                q = find(any(relaxed, 2));
                dLo = sum(offLo(q, :) .* relaxed(q, :), 2);
                dHi = sum(offHi(q, :) .* relaxed(q, :), 2);
            end
            q = q(:); dLo = dLo(:); dHi = dHi(:);
            n = numel(q); m = S.nVar;
            pick = zeros(obj.OutputSize, n);
            pick(sub2ind(size(pick), q, (1:n)')) = 1;
            V = [slope * S.V, pick];
            V(:, 1) = V(:, 1) + const;
            C = [S.C zeros(size(S.C, 1), n); zeros(n, m) eye(n); zeros(n, m) -eye(n)];
            d = [S.d; dHi; -dLo];
            if perEdge                                % lo <= slope*x + delta <= hi
                p = p(:); sk = slope(k); sk = sk(:);
                row = [sk .* S.V(p, 2:end), eye(n)];
                shift = sk .* S.V(p, 1);
                C = [C; row; -row];
                d = [d; reshape(hi(k), [], 1) - shift; shift - reshape(lo(k), [], 1)];
            end
            if isempty(S.predicate_lb) || isempty(S.predicate_ub)
                R = Star(V, C, d);
            else
                R = Star(V, C, d, [S.predicate_lb; dLo], [S.predicate_ub; dHi]);
            end
        end

    end

    methods (Static, Access = private)

        function bool = isBox(S)
            % true if the predicate bounds alone imply C*a <= d. The estimated
            % ranges are then exact.
            bool = false;
            if isempty(S.predicate_lb) || isempty(S.predicate_ub)
                return
            end
            top = max(S.C, 0) * S.predicate_ub + min(S.C, 0) * S.predicate_lb;
            bool = all(top <= S.d + 1e-12 * (1 + abs(S.d)));
        end

        function S = restrict(S, p, a, b, useA, useB)
            % Intersect with a <= x_p <= b, dropping sides that change nothing
            row = S.V(p, 2:end); c = S.V(p, 1);
            C = S.C; d = S.d;
            if useB
                C = [C; row]; d = [d; b - c];
            end
            if useA
                C = [C; -row]; d = [d; c - a];
            end
            lb = S.predicate_lb; ub = S.predicate_ub;
            if isempty(lb) || isempty(ub)
                S = Star(S.V, C, d);
                return
            end
            % If x_p is a multiple of one predicate variable, as for a box, also
            % move the cut into its bounds. Estimated ranges then stay exact and
            % the first layer needs no LPs.
            j = find(row);
            if numel(j) == 1
                ends = sort(([a b] - c) / row(j));
                l = max(lb(j), ends(1)); u = min(ub(j), ends(2));
                if l <= u
                    lb(j) = l; ub(j) = u;
                end
            end
            S = Star(S.V, C, d, lb, ub);
        end

        function S = asDouble(S)
            if ~isa(S.V, 'double')
                S = S.changeVarsPrecision('double');
            end
        end

    end

end
