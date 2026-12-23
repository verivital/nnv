classdef NeuralCBF < handle
    % NeuralCBF - verification of neural control barrier functions
    %
    % A control barrier function h proves that a system x' = f(x) + g(x)*u stays in
    % the safe set {h >= 0}. This class proves or refutes its conditions for a
    % barrier given by a neural network (MLP or KAN), over the whole domain:
    %
    %   initial      h >= 0 on the initial set
    %   unsafe       h < 0 on the unsafe set
    %   derivative   dh/dt + alpha(h) >= 0 on the safe set and a thin band around it
    %   containment  h < 0 on the faces of the domain, so that no trajectory leaves
    %                the region where the other conditions were checked
    %   input        the controller respects InputSet on the safe set
    %
    % Example
    %   f = @(x, u) [x(2); 9.8*sin(x(1)) + u(1)];
    %   cbf = NeuralCBF(h, f, Box([-0.8; -0.8], [0.8; 0.8]));
    %   cbf.InputSet = Box(-14, 14);
    %   cbf.Controller = policy;                  % optional, NN or function handle
    %   cbf.Initial = Box([-0.1; -0.1], [0.1; 0.1]);
    %   cbf.Unsafe = {Box([0.7; -0.8], [0.8; 0.8]), HalfSpace([1 0], -0.7)};
    %   r = cbf.verify();
    %   disp(r.summary)
    %
    % Results follow the NNV convention: 1 = verified, 0 = refuted with a
    % counterexample, 2 = unknown.
    %
    % Notes
    %   - Without a Controller, the derivative condition asks whether some input of
    %     InputSet works at every state. On a kink of the barrier (ReLU, order-1
    %     KAN) one input must work for the gradients on all sides, otherwise the
    %     result is unknown. Whether the inputs can be combined into a Lipschitz
    %     feedback law is a separate question.
    %   - Regions count inside the domain only. A Box that does not fit is an error,
    %     a HalfSpace or a function is restricted to the domain. A region outside
    %     the domain is an error, because checking it would prove nothing.
    %   - Bounds are padded for rounding errors, directed rounding is not used.
    %
    % See also NNEnclosure, KANLayer, load_KAN_from_mat

    properties
        Barrier = [];             % NN with one output
        Dynamics = [];            % function handle @(x) or @(x, u), affine in u, or
                                  % a NonLinearODE. Evaluated on numbers and on
                                  % CORA intervals: write sqrt(sum(x.^2)), not norm
        Domain = [];              % Box, the region where the conditions are checked
        InputSet = [];            % Box of admissible inputs
        Controller = [];          % NN or function handle, [] = best admissible input
        Initial = [];             % region(s): Box, HalfSpace, a function r with
        Unsafe = [];              %   r(x) <= 0 inside, or a cell array (union)
        Alpha = 1;                % number, function handle with Alpha(0) = 0 (or
                                  %   less, which asks for more), or [] to require
                                  %   dh/dt >= 0 near {h = 0} only
        SafeWhen = 'nonnegative'; % or 'nonpositive', if {h <= 0} is the safe set
        Band = 1e-6;              % width of the band around the safe set
    end

    properties (Access = private)
        E = [];                   % NNEnclosure of the barrier
        C = [];                   % NNEnclosure of a network controller
        f = [];                   % dynamics as @(x, u)
        nU = 0;                   % number of inputs
        sgn = 1;
        linear = true;            % option bounds
    end

    properties (Constant, Hidden)
        CONDITIONS = {'initial', 'unsafe', 'derivative', 'containment', 'input'};
        VIOLATION = 1e-10;        % smallest violation that is reported
        MIN_WIDTH = 1e-10;        % boxes are not split below this relative width
    end

    methods

        function obj = NeuralCBF(barrier, dynamics, domain)
            % @barrier: NN with one output
            % @dynamics: see the property Dynamics
            % @domain: Box
            if nargin == 0
                return
            end
            obj.Barrier = barrier;
            obj.Dynamics = dynamics;
            obj.Domain = domain;
        end

        function result = verify(obj, options)
            % @options: struct with optional fields
            %   conditions  cell array of condition names, default: all that apply
            %   maxBoxes    budget of boxes per condition and region, default 1e5
            %   timeout     seconds for the whole call, default 300
            %   samples     random points tried per region, default 1000
            %   bounds      'linear' (default) also bounds each condition as a whole
            %               by a linear function of the state where the simpler
            %               'interval' bounds do not decide it
            % @result: struct with
            %   result      1 = verified, 0 = refuted, 2 = unknown, over the
            %               conditions that were checked
            %   conditions  one struct per condition with the fields result,
            %               counterexample, margin, boxes, time and reason
            %   summary     the same as text
            if nargin < 2
                options = struct;
            end
            opt = struct('conditions', {{}}, 'maxBoxes', 1e5, 'timeout', 300, ...
                'samples', 1000, 'bounds', 'linear');
            names = fieldnames(options);
            for i = 1:numel(names)
                if ~isfield(opt, names{i})
                    error('Unknown option %s, choose from: %s', names{i}, ...
                        strjoin(fieldnames(opt)', ', '));
                end
                opt.(names{i}) = options.(names{i});
            end
            if ~any(strcmp(opt.bounds, {'linear', 'interval'}))
                error('Option bounds must be linear or interval');
            end
            obj.linear = strcmp(opt.bounds, 'linear');
            obj.prepare();
            regions.initial = obj.regions(obj.Initial, 'initial', true);
            regions.unsafe = obj.regions(obj.Unsafe, 'unsafe', false);
            obj.checkIntervals(regions);
            todo = obj.selectConditions(opt.conditions);
            obj.refuseOutside(regions, todo, opt);
            opt.clock = tic;

            conditions = struct;
            for i = 1:numel(todo)
                name = todo{i};
                switch name
                    case 'initial'
                        r = obj.checkSign(regions.initial, 1, opt);
                    case 'unsafe'
                        r = obj.checkSign(regions.unsafe, -1, opt);
                    case 'containment'
                        r = obj.checkSign(obj.faces(), -1, opt);
                    case 'derivative'
                        r = obj.search(obj.Domain.lb, obj.Domain.ub, ...
                            @(l, u) obj.derivativeMargin(l, u), ...
                            @(X, l, u) obj.derivativeViolation(X, l, u), opt);
                    case 'input'
                        r = obj.search(obj.Domain.lb, obj.Domain.ub, ...
                            @(l, u) obj.inputMargin(l, u), ...
                            @(X, l, u) obj.inputViolation(X), opt);
                end
                conditions.(name) = r;
            end
            all_ = cellfun(@(c) conditions.(c).result, todo);
            result.result = NeuralCBF.combine(all_);
            result.conditions = conditions;
            result.summary = NeuralCBF.describe(result);
        end

    end

    methods (Access = private) % problem setup

        function prepare(obj)
            if ~isa(obj.Domain, 'Box')
                error('Domain must be a Box');
            end
            n = obj.Domain.dim;
            % A best input is chosen per box. On a kink at the edge of the box it can
            % lead to the other side, so the gradients there count too. In a closed
            % loop the vector field is continuous, and the box on that side is enough.
            bothSides = isempty(obj.Controller) && ~isempty(obj.InputSet);
            obj.E = NNEnclosure(obj.Barrier, bothSides);
            if obj.E.nOut ~= 1 || obj.E.nIn ~= n
                error('The barrier must map %d states to one output, it maps %d to %d', ...
                    n, obj.E.nIn, obj.E.nOut);
            end
            switch obj.SafeWhen
                case 'nonnegative', obj.sgn = 1;
                case 'nonpositive', obj.sgn = -1;
                otherwise, error('SafeWhen must be ''nonnegative'' or ''nonpositive''');
            end
            if ~(obj.Band > 0)
                error('Band must be positive');
            end
            if isnumeric(obj.Alpha) && ~isempty(obj.Alpha) && ~(isscalar(obj.Alpha) && obj.Alpha >= 0)
                error('Alpha must be a number >= 0, a function handle, or []');
            end

            % dynamics
            dyn = obj.Dynamics;
            needsInput = false;
            if ~isa(dyn, 'function_handle')
                if isa(dyn, 'DNonLinearODE') || isa(dyn, 'DLinearODE')
                    error('Discrete-time plants are not supported');
                end
                needsInput = dyn.nI > 0;
                dyn = dyn.dynamics_func;
                if ~isa(dyn, 'function_handle')
                    dyn = str2func(dyn);
                end
            elseif nargin(dyn) ~= 1
                needsInput = true;
            end
            if nargin(dyn) == 1
                obj.f = @(x, u) dyn(x);
            else
                obj.f = @(x, u) dyn(x, u);
            end

            % inputs
            obj.nU = 0; obj.C = [];
            if ~isempty(obj.InputSet)
                obj.nU = obj.InputSet.dim;
            end
            if ~isempty(obj.Controller)
                if isa(obj.Controller, 'NN')
                    obj.C = NNEnclosure(obj.Controller);
                    if obj.C.nIn ~= n
                        error('The controller has %d inputs, the system %d states', obj.C.nIn, n);
                    end
                    nC = obj.C.nOut;
                else
                    nC = numel(obj.Controller(obj.Domain.center));
                end
                if obj.nU > 0 && obj.nU ~= nC
                    error('The controller has %d outputs, InputSet %d dimensions', nC, obj.nU);
                end
                obj.nU = nC;
            end
            if needsInput && obj.nU == 0
                error('A system with inputs needs an InputSet or a Controller');
            end
            x = obj.Domain.center;
            y = obj.f(x, zeros(obj.nU, 1));
            if ~isequal(size(y), [n 1])
                error('The dynamics must return a %d x 1 vector', n);
            end
            if isempty(obj.Controller) && obj.nU > 0
                obj.requireAffine();
            end
        end

        function checkIntervals(obj, regions)
            % The functions given by the user must also give bounds on intervals.
            % Some do not: norm of a CORA interval is one number, its largest value.
            lb = obj.Domain.lb; ub = obj.Domain.ub;
            if ~isempty(obj.Controller) && isempty(obj.C)
                NeuralCBF.checkInterval(@(x) obj.Controller(x), lb, ub, 'The controller');
            end
            if obj.nU == 0
                NeuralCBF.checkInterval(@(x) obj.f(x, zeros(0, 1)), lb, ub, 'The dynamics');
            elseif isempty(obj.Controller)
                u = obj.InputSet.center;
                NeuralCBF.checkInterval(@(x) obj.f(x, u), lb, ub, 'The dynamics');
            else
                n = numel(lb);                        % the input is an interval too
                if isempty(obj.InputSet)
                    ulb = -ones(obj.nU, 1); uub = -ulb;
                else
                    ulb = obj.InputSet.lb; uub = obj.InputSet.ub;
                end
                NeuralCBF.checkInterval(@(z) obj.f(z(1:n), z(n + (1:obj.nU))), ...
                    [lb; ulb], [ub; uub], 'The dynamics');
            end
            if isa(obj.Alpha, 'function_handle')
                NeuralCBF.checkInterval(obj.Alpha, -1, 1, 'Alpha');
                % With a positive value h may decrease at h = 0, so trajectories
                % may leave the safe set although the condition holds. The
                % negation also catches NaN.
                if ~(obj.Alpha(0) <= 0)
                    error('Alpha must be 0 at 0 (a class-K function), got Alpha(0) = %g', obj.Alpha(0));
                end
            end
            for name = {'initial', 'unsafe'}
                parts = regions.(name{1});
                for i = 1:size(parts, 1)
                    if ~isempty(parts{i, 3})
                        NeuralCBF.checkInterval(parts{i, 3}, parts{i, 1}, parts{i, 2}, ...
                            ['The ' name{1} ' region']);
                    end
                end
            end
        end

        function refuseOutside(obj, regions, names, opt)
            % Error if a region given by a function lies outside the domain. Every
            % box would be dismissed as outside the region, and the condition would
            % count as verified although nothing was checked.
            opt.maxBoxes = 2000;                  % enough for a region that is far away
            opt.timeout = min(5, opt.timeout);
            for name = {'initial', 'unsafe'}
                if ~any(strcmp(name{1}, names))
                    continue
                end
                parts = regions.(name{1});
                for i = 1:size(parts, 1)
                    [lb, ub, r] = parts{i, :};
                    if isempty(r)
                        continue                  % a Box, compared with the domain already
                    end
                    opt.clock = tic;
                    % Proves that no state is in the region, or finds one. A region
                    % that is only hard to find ends in neither, and is accepted.
                    out = obj.search(lb, ub, ...
                        @(l, u) max(NeuralCBF.ends(r(interval(l, u)), [])), ...
                        @(X, l, u) NeuralCBF.member(X, r), opt);
                    if out.result == 1
                        error(['The %s region lies outside the domain, so checking it ' ...
                            'would prove nothing'], name{1});
                    end
                end
            end
        end

        function requireAffine(obj)
            % The best input is found at a corner of InputSet, which needs
            % dynamics that are affine in every input
            lb = obj.InputSet.lb; ub = obj.InputSet.ub;
            for i = 1:5
                x = obj.Domain.lb + rand(obj.Domain.dim, 1) .* (obj.Domain.ub - obj.Domain.lb);
                u = lb + rand(obj.nU, 1) .* (ub - lb);
                v = lb + rand(obj.nU, 1) .* (ub - lb);
                mid = obj.f(x, (u + v) / 2);
                ends = (obj.f(x, u) + obj.f(x, v)) / 2;
                if any(abs(mid - ends) > 1e-6 * (1 + abs(mid) + abs(ends)))
                    error(['The dynamics are not affine in the input. Set a Controller, ' ...
                        'or rewrite them as f(x) + g(x)*u']);
                end
            end
        end

        function names = selectConditions(obj, wanted)
            applies = struct('initial', ~isempty(obj.Initial), 'unsafe', ~isempty(obj.Unsafe), ...
                'derivative', true, 'containment', true, ...
                'input', ~isempty(obj.Controller) && ~isempty(obj.InputSet));
            if isempty(wanted)
                names = obj.CONDITIONS(cellfun(@(c) applies.(c), obj.CONDITIONS));
                return
            end
            names = cellstr(wanted);
            for i = 1:numel(names)
                if ~any(strcmp(names{i}, obj.CONDITIONS))
                    error('Unknown condition %s, choose from: %s', names{i}, ...
                        strjoin(obj.CONDITIONS, ', '));
                elseif ~applies.(names{i})
                    error('Condition %s needs a region, or a Controller and an InputSet', names{i});
                end
            end
        end

        function parts = regions(obj, spec, name, mustFit)
            % Turn a region into a cell array with rows {lb, ub, r}, where r(x) <= 0
            % describes the part of the box that belongs to it ([] = all of it)
            parts = cell(0, 3);
            if isempty(spec)
                return
            end
            if ~iscell(spec)
                if numel(spec) > 1
                    spec = num2cell(spec);
                else
                    spec = {spec};
                end
            end
            lb = obj.Domain.lb; ub = obj.Domain.ub;
            for i = 1:numel(spec)
                s = spec{i};
                if isa(s, 'function_handle')
                    parts(end + 1, :) = {lb, ub, s}; %#ok<AGROW>
                    continue
                elseif ~isa(s, 'Box') && ~isa(s, 'HalfSpace')
                    error(['The %s region must be a Box, a HalfSpace, a function r ' ...
                        'with r(x) <= 0 inside, or a cell array of these'], name);
                elseif s.dim ~= obj.Domain.dim
                    error('The %s region has %d dimensions, the domain %d', ...
                        name, s.dim, obj.Domain.dim);
                end
                if isa(s, 'HalfSpace')
                    if any(max(s.G, 0) * lb + min(s.G, 0) * ub > s.g)
                        error('The %s region lies outside the domain', name);
                    end
                    G = s.G; g = s.g;
                    parts(end + 1, :) = {lb, ub, @(x) G * x - g}; %#ok<AGROW>
                else
                    if any(s.ub < lb) || any(s.lb > ub)
                        error('The %s region lies outside the domain', name);
                    elseif mustFit && (any(s.lb < lb) || any(s.ub > ub))
                        error('The %s region is not contained in the domain', name);
                    end
                    parts(end + 1, :) = {max(s.lb, lb), min(s.ub, ub), []}; %#ok<AGROW>
                end
            end
        end

        function parts = faces(obj)
            n = obj.Domain.dim;
            parts = cell(0, 3);
            for i = 1:n
                for side = [obj.Domain.lb(i), obj.Domain.ub(i)]
                    lb = obj.Domain.lb; ub = obj.Domain.ub;
                    lb(i) = side; ub(i) = side;
                    parts(end + 1, :) = {lb, ub, []}; %#ok<AGROW>
                end
            end
        end

    end

    methods (Access = private) % bounds over boxes

        function [lo, hi] = barrierRange(obj, lb, ub)
            B = obj.E.bounds(lb, ub);
            [lo, hi] = obj.orient(B.lb, B.ub);
        end

        function [lo, hi] = orient(obj, lo, hi)
            % Switch to the convention that h >= 0 is safe
            if obj.sgn < 0
                [lo, hi] = deal(-hi, -lo);
            end
        end

        function [lo, hi] = controlRange(obj, lb, ub)
            if ~isempty(obj.C)
                B = obj.C.bounds(lb, ub);
                lo = B.lb; hi = B.ub;
            else
                [lo, hi] = NeuralCBF.ends(obj.Controller(interval(lb, ub)), obj.nU);
            end
        end

        function m = derivativeMargin(obj, lb, ub)
            % Lower bound of dh/dt + alpha(h), or inf if the box is irrelevant
            x = interval(lb, ub);
            if obj.nU == 0
                fields = {obj.f(x, zeros(0, 1))};
            elseif ~isempty(obj.Controller)
                [ulo, uhi] = obj.controlRange(lb, ub);
                fields = {obj.f(x, interval(ulo, uhi))};
            else
                % Two ways to choose the input, the better one counts. First, the
                % best input at the centre is valid for the whole box. Second, the
                % input may depend on the gradient v: with u = uc + diag(ur)*w,
                % the best derivative is v*f(x,uc) + sum_j |v*g_j(x)|*ur_j.
                uc = obj.InputSet.center;
                ur = obj.InputSet.ub - uc;
                fields = cell(1, 2 + obj.nU);
                fields{1} = obj.f(x, obj.bestInput(0.5 * (lb + ub)));
                fields{2} = obj.f(x, uc);
                for j = 1:obj.nU
                    u = uc; u(j) = u(j) + ur(j);
                    fields{2 + j} = obj.f(x, u) - fields{2};
                end
            end
            n = obj.Domain.dim; K = numel(fields);
            Fl = zeros(n, K); Fu = Fl;
            for k = 1:K
                [Fl(:, k), Fu(:, k)] = NeuralCBF.ends(fields{k}, n);
            end
            % Split every vector field into a fixed vector and a remainder that
            % vanishes with the box. The derivative along the fixed vector keeps
            % the components of the gradient together.
            mid = 0.5 * (Fl + Fu);
            mid(~isfinite(mid)) = 0;
            B = obj.E.bounds(lb, ub, mid);
            [hl, hu] = obj.orient(B.lb, B.ub);
            if hu < -obj.Band || (isempty(obj.Alpha) && hl > 0)
                m = inf;
                return
            end
            [tl, tu] = obj.orient(B.dirLb, B.dirUb);
            [Jl, Ju] = obj.orient(B.jacLb', B.jacUb');
            rl = Fl - mid; ru = Fu - mid;
            p = cat(3, Jl .* rl, Jl .* ru, Ju .* rl, Ju .* ru);
            % a few units of rounding on top
            pad = 1e-13 * (1 + sum(max(abs(Jl), abs(Ju)) .* max(abs(Fl), abs(Fu)), 1));
            tl = tl + sum(min(p, [], 3), 1) - pad;
            tu = tu + sum(max(p, [], 3), 1) + pad;
            m = tl(1);
            if K > 1
                m = max(m, tl(2) + sum(max(0, max(tl(3:end), -tu(3:end)))));
            end
            a = obj.alphaLower(hl, hu);
            m = m + a - 1e-15 * (abs(m) + abs(a));
            if isnan(m)
                m = -inf;
            end
            if obj.linear && ~(m > 0)
                m = max(m, obj.linearMargin(lb, ub, hl, hu));
            end
        end

        function m = linearMargin(obj, lb, ub, hl, hu)
            % Bound the whole condition by one linear function of x, whose error is
            % quadratic in the box. With F(x) = Fc + A*(x - c) + e,
            %   J*F = J*Fc + (J*A)*(x - c) + J*e.
            m = -inf;
            c = 0.5 * (lb + ub); r = max(ub - c, c - lb);
            try
                x = DualInterval.variable(lb, ub);
                if obj.nU == 0
                    u = zeros(0, 1); uc = u;
                elseif isempty(obj.Controller)
                    u = obj.bestInput(c); uc = u;     % valid for the whole box
                elseif ~isempty(obj.C)
                    B = obj.C.bounds(lb, ub);
                    u = DualInterval(interval(B.lb, B.ub), B.jacLb, B.jacUb);
                    uc = obj.pointControl(c);
                else
                    u = obj.Controller(x); uc = obj.pointControl(c);
                end
                F = obj.f(x, u);
                % one object with one row per state, not an array of objects
                if ~isa(F, 'DualInterval') || builtin('numel', F) ~= 1 ...
                        || ~isequal(size(F.lo), [numel(c) numel(c)])
                    return
                end
            catch
                return                                % no derivative rule
            end
            [Fl, Fu] = NeuralCBF.ends(obj.f(interval(c, c), uc), numel(c));
            Fc = 0.5 * (Fl + Fu);
            A = 0.5 * (F.lo + F.hi);
            err = max(F.hi - A, A - F.lo) * r + (Fu - Fl) + 1e-13 * (1 + abs(Fc));
            if ~all(isfinite([A(:); err; Fc]))
                return
            end
            a = 0;
            if isnumeric(obj.Alpha) && ~isempty(obj.Alpha)
                a = obj.Alpha;
            end
            s = obj.sgn;
            [p, q, B] = obj.E.linearBounds(lb, ub, [A Fc], [s*a s; -s 0; s 0]);
            [Dl, Du] = obj.orient(B.dirLb(1:end-1), B.dirUb(1:end-1));
            mid = 0.5 * (Dl + Du);
            rad = max(Du - mid, mid - Dl) + 1e-13 * (1 + abs(mid));
            off = q(1) - rad * r - max(abs(B.jacLb), abs(B.jacUb)) * err;
            if isa(obj.Alpha, 'function_handle')
                off = off + obj.alphaLower(hl, hu);
            end
            % the condition only has to hold where -h - Band <= 0
            m = NeuralCBF.minimumOnBox(p(1, :) + mid, off, r, p(2, :), q(2) - obj.Band);
            if isempty(obj.Alpha)                     % and where h <= 0
                m = max(m, NeuralCBF.minimumOnBox(p(1, :) + mid, off, r, p(3, :), q(3)));
            end
            if isnan(m)
                m = -inf;
            end
        end

        function a = alphaLower(obj, lo, hi)
            if isempty(obj.Alpha)
                a = 0;
            elseif isnumeric(obj.Alpha)
                a = obj.Alpha * lo;
            else
                a = NeuralCBF.ends(obj.Alpha(interval(lo, hi)), 1);
            end
        end

        function m = inputMargin(obj, lb, ub)
            [~, hu] = obj.barrierRange(lb, ub);
            if hu < -obj.Band
                m = inf;
                return
            end
            [ulo, uhi] = obj.controlRange(lb, ub);
            m = min([ulo - obj.InputSet.lb; obj.InputSet.ub - uhi]);
            if m >= 0
                m = max(m, realmin);                  % touching the limit is allowed
            end
        end

        function m = signMargin(obj, lb, ub, side, r)
            % side = 1: h >= 0, side = -1: h < 0, both on {r(x) <= 0}
            if ~isempty(r)
                rl = NeuralCBF.ends(r(interval(lb, ub)), []);
                if any(rl > 0)
                    m = inf;
                    return
                end
            end
            [lo, hi] = obj.barrierRange(lb, ub);
            if obj.linear && ((side > 0 && lo < 0) || (side < 0 && hi >= 0))
                [p, q] = obj.E.linearBounds(lb, ub, zeros(numel(lb), 1), [side*obj.sgn 0]);
                m = NeuralCBF.minimumOnBox(p, q, 0.5 * (ub - lb) .* (1 + eps));
                if side > 0, lo = max(lo, m); else, hi = min(hi, -m); end
            end
            if side > 0
                m = lo;
                if m >= 0
                    m = max(m, realmin);              % h = 0 is allowed
                end
            else
                m = -hi;
            end
        end

    end

    methods (Access = private) % evaluation at points

        function [h, J] = pointBarrier(obj, X)
            % h is 1 x N and the gradients J are n x N
            if nargout > 1
                [h, J] = obj.E.valueAndJacobian(X);
                J = obj.sgn * reshape(J, size(X));
            else
                h = obj.E.valueAndJacobian(X);
            end
            h = obj.sgn * h;
        end

        function u = bestInput(obj, x, J)
            % Corner of InputSet that maximises the derivative of h at x
            if nargin < 3
                [~, J] = obj.pointBarrier(x);
            end
            u = obj.InputSet.lb;
            f0 = obj.f(x, u);
            best = u;
            for j = 1:obj.nU
                v = u; v(j) = obj.InputSet.ub(j);
                if J' * (obj.f(x, v) - f0) > 0
                    best(j) = v(j);
                end
            end
            u = best;
        end

        function u = pointControl(obj, x)
            if ~isempty(obj.C)
                u = obj.C.valueAndJacobian(x);
            else
                u = obj.Controller(x);
                u = u(:);
            end
        end

        function x = derivativeViolation(obj, X, lb, ub)
            if obj.E.hasKinks()
                % The slope used on a kink need not be a limit of nearby gradients,
                % and box centres and faces often lie on one: stay just inside.
                w = ub - lb;
                lb = lb + 1e-3 * (0.5 + 0.5 * rand(size(lb))) .* w;
                ub = ub - 1e-3 * (0.5 + 0.5 * rand(size(ub))) .* w;
                X = min(max(X + 1e-3 * (rand(size(X)) - 0.5) .* w, lb), ub);
            end
            if isempty(obj.Alpha)                     % look near the boundary
                X = obj.toBoundary(X, lb, ub);
            end
            [h, J] = obj.pointBarrier(X);
            if isempty(obj.Alpha)
                near = find(h >= -obj.Band & h <= 0);
            else
                near = find(h >= 0);
            end
            x = []; worst = obj.VIOLATION;
            for i = near
                xi = X(:, i);
                if obj.nU == 0
                    u = zeros(0, 1);
                elseif isempty(obj.Controller)
                    u = obj.bestInput(xi, J(:, i));
                else
                    u = obj.pointControl(xi);
                end
                v = -J(:, i)' * obj.f(xi, u);
                if isnumeric(obj.Alpha) && ~isempty(obj.Alpha)
                    v = v - obj.Alpha * h(i);
                elseif ~isempty(obj.Alpha)
                    v = v - obj.Alpha(h(i));
                end
                if v > worst
                    worst = v; x = xi;
                end
            end
        end

        function X = toBoundary(obj, X, lb, ub)
            % Move points onto h = -Band/2 along the gradient, within their box
            target = -0.5 * obj.Band;
            for i = 1:30
                [h, J] = obj.pointBarrier(X);
                todo = abs(h - target) > 0.4 * obj.Band;
                if ~any(todo)
                    break
                end
                step = (h - target) .* J ./ max(sum(J.^2, 1), realmin);
                Y = min(max(X - step, lb), ub);
                X(:, todo) = Y(:, todo);
            end
        end

        function x = inputViolation(obj, X)
            h = obj.pointBarrier(X);
            x = []; worst = obj.VIOLATION;
            for i = find(h >= 0)
                u = obj.pointControl(X(:, i));
                v = max([obj.InputSet.lb - u; u - obj.InputSet.ub]);
                if v > worst
                    worst = v; x = X(:, i);
                end
            end
        end

        function x = signViolation(obj, X, side, r)
            h = obj.pointBarrier(X);
            if side > 0
                bad = find(h < -obj.VIOLATION);
            else
                bad = find(h >= 0);
            end
            x = [];
            for i = bad
                if isempty(r) || all(r(X(:, i)) <= 0)
                    x = X(:, i);
                    return
                end
            end
        end

    end

    methods (Access = private) % branch and bound

        function out = checkSign(obj, parts, side, opt)
            % One result for a union of regions, every one of which must hold
            for i = 1:size(parts, 1)
                [lb, ub, r] = parts{i, :};
                p = obj.search(lb, ub, @(l, u) obj.signMargin(l, u, side, r), ...
                    @(X, l, u) obj.signViolation(X, side, r), opt);
                if i == 1
                    out = p;
                    continue
                end
                both = NeuralCBF.combine([out.result p.result]);
                boxes = out.boxes + p.boxes; time = out.time + p.time;
                margin = min([out.margin p.margin]);
                if p.result == both && out.result ~= both
                    out = p;
                end
                out.boxes = boxes; out.time = time;
                if both == 1
                    out.margin = margin;
                end
                if both == 0
                    return
                end
            end
        end

        function out = search(obj, lb, ub, margin, violation, opt)
            % Prove margin > 0 on the box, or find a violation. Boxes that are not
            % decided are split in half, breadth first.
            % @margin: (lb, ub) -> certified lower bound, inf = does not apply
            % @violation: (X, lb, ub) -> a violating point or []
            t0 = tic;
            out = struct('result', 1, 'counterexample', [], 'margin', [], ...
                'boxes', 0, 'time', 0, 'reason', '');
            scale = obj.Domain.ub - obj.Domain.lb;
            X = lb + rand(numel(lb), opt.samples) .* (ub - lb);
            out.counterexample = violation(X, lb, ub);
            if ~isempty(out.counterexample)
                out.result = 0; out.time = toc(t0);
                return
            end
            worst = inf;
            L = lb; U = ub;
            while ~isempty(L)
                n = size(L, 2);
                open = false(1, n);
                for i = 1:n
                    if out.boxes >= opt.maxBoxes
                        out.reason = sprintf('maxBoxes = %d reached', opt.maxBoxes);
                    elseif toc(opt.clock) > opt.timeout
                        out.reason = 'timeout';
                    end
                    if ~isempty(out.reason)
                        out.result = 2; out.time = toc(t0);
                        return
                    end
                    out.boxes = out.boxes + 1;
                    m = margin(L(:, i), U(:, i));
                    if m > 0
                        worst = min(worst, m);
                        continue
                    end
                    out.counterexample = violation(0.5 * (L(:, i) + U(:, i)), L(:, i), U(:, i));
                    if ~isempty(out.counterexample)
                        out.result = 0; out.time = toc(t0);
                        return
                    end
                    open(i) = true;
                end
                L = L(:, open); U = U(:, open);
                if isempty(L)
                    break
                end
                [width, k] = max((U - L) ./ scale, [], 1);
                if any(width <= obj.MIN_WIDTH)
                    out.result = 2; out.time = toc(t0);
                    out.reason = 'undecided at working precision: almost no slack';
                    return
                end
                j = sub2ind(size(L), k, 1:size(L, 2));
                mid = 0.5 * (L(j) + U(j));
                L2 = L; U2 = U;
                U2(j) = mid; L2(j) = mid;
                L = [L, L2]; U = [U2, U];
            end
            out.margin = worst;
            out.time = toc(t0);
        end

    end

    methods (Static, Hidden)

        function m = minimumOnBox(p, q, r, g, k)
            % Lower bound of min p*y + q over |y| <= r, subject to g*y + k <= 0
            % @p, @g: 1 x n, @r: n x 1. inf if no y meets the constraint.
            %
            % For beta >= 0, min p*y + q + beta*(g*y + k) is a lower bound. It is
            % concave and piecewise linear in beta, so one of its breakpoints is best.
            m = q - abs(p) * r;
            if nargin < 4
                return
            end
            size_ = abs(k) + abs(g) * r;
            if k - abs(g) * r > 64 * eps * size_
                m = inf;
                return
            end
            beta = -p ./ g;
            beta = beta(isfinite(beta) & beta > 0);
            for t = beta
                v = q + t * k - abs(p + t * g) * r;
                m = max(m, v - 64 * eps * (abs(q) + abs(p) * r + t * size_));
            end
        end

    end

    methods (Static, Access = private)

        function checkInterval(F, lb, ub, name)
            % Error if F(box) does not contain F at random points of the box
            for i = 1:3
                a = lb + rand(size(lb)) .* (ub - lb); b = lb + rand(size(lb)) .* (ub - lb);
                a_ = min(a, b); b_ = max(a, b);
                [lo, hi] = NeuralCBF.ends(F(interval(a_, b_)), []);
                for j = 1:10
                    y = F(a_ + rand(size(a_)) .* (b_ - a_));
                    y = double(y(:));
                    tol = 1e-9 * (1 + abs(y));
                    if any(y < lo - tol | y > hi + tol)
                        error(['%s cannot be bounded: evaluated on an interval, it does ' ...
                            'not contain its values at points inside. norm is a common ' ...
                            'cause, write sqrt(sum(x.^2)) instead'], name);
                    end
                end
            end
        end

        function x = member(X, r)
            % The first column of X in the region {r(x) <= 0}, [] if there is none
            x = [];
            for i = 1:size(X, 2)
                if all(r(X(:, i)) <= 0)
                    x = X(:, i);
                    return
                end
            end
        end

        function [lo, hi] = ends(I, n)
            % Bounds of a CORA interval or of a constant
            if isnumeric(I)
                lo = I; hi = I;
            else
                lo = infimum(I); hi = supremum(I);
            end
            lo = lo(:); hi = hi(:);
            if ~isempty(n) && numel(lo) ~= n
                error('A user function returned %d values instead of %d', numel(lo), n);
            end
        end

        function r = combine(results)
            if any(results == 0)
                r = 0;
            elseif any(results == 2)
                r = 2;
            else
                r = 1;
            end
        end

        function text = describe(result)
            word = {'REFUTED', 'VERIFIED', 'UNKNOWN'};
            text = sprintf('CBF verification: %s', word{result.result + 1});
            names = fieldnames(result.conditions);
            for i = 1:numel(names)
                c = result.conditions.(names{i});
                note = c.reason;
                if ~isempty(c.counterexample)
                    note = ['at x = ' mat2str(c.counterexample', 5)];
                end
                text = sprintf('%s\n  %-12s %-9s %7d boxes %7.2f s  %s', text, names{i}, ...
                    word{c.result + 1}, c.boxes, c.time, note);
            end
        end

    end

end
