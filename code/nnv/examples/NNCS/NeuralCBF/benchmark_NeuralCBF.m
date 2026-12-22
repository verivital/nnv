function T = benchmark_NeuralCBF(plants, barriers, bounds)
% T = benchmark_NeuralCBF(plants, barriers, bounds)
%
% Verify five barrier architectures on two plants with the same call.
%   plants:   subset of {'pendulum', 'van_der_pol'}
%   barriers: subset of {'tanh', 'silu', 'relu', 'kan_cubic', 'kan_pwl'}
%   bounds:   'linear' (default) or 'interval', see NeuralCBF.verify
%   T:        table with verdict, failed conditions, boxes and time
%
% Every verdict is checked against 40,000 states evaluated without bounds. The
% networks were fitted by regression, so some of them are not barrier functions.

    if nargin < 1
        plants = {'pendulum', 'van_der_pol'};
    end
    if nargin < 2
        barriers = {'tanh', 'silu', 'relu', 'kan_cubic', 'kan_pwl'};
    end
    if nargin < 3
        bounds = 'linear';
    end
    word = {'REFUTED', 'VERIFIED', 'UNKNOWN'};
    rows = cell(0, 7);
    for p = 1:numel(plants)
        for k = 1:numel(barriers)
            net = load_barrier([plants{p} '_' barriers{k}]);
            if strcmp(plants{p}, 'pendulum')
                b = 0.8; r = 0.05;
                f = @(x, u) [x(2); 9.8 * sin(x(1)) + u(1)];
                modes = {'best', []; 'loop', @(x) -20.0976 * x(1) - 7.0849 * x(2)};
            else
                b = 1.5; r = 0.45;
                f = @(x) [-x(2); x(1) + (x(1)^2 - 1) * x(2)];
                modes = {'none', []};
            end
            for m = 1:size(modes, 1)
                cbf = NeuralCBF(net, f, Box([-b; -b], [b; b]));
                cbf.Controller = modes{m, 2};
                if strcmp(plants{p}, 'pendulum')
                    cbf.InputSet = Box(-14, 14);
                end
                cbf.Initial = Box([-r; -r], [r; r]);
                o = 0.9 * b;
                cbf.Unsafe = {Box([o; -b], [b; b]), Box([-b; -b], [-o; b]), ...
                              Box([-b; o], [b; b]), Box([-b; -b], [b; -o])};
                t = tic; res = cbf.verify(struct('bounds', bounds)); t = toc(t);
                check(net, f, modes{m, 2}, plants{p}, b, res);
                names = fieldnames(res.conditions);
                failed = names(cellfun(@(c) res.conditions.(c).result ~= 1, names));
                boxes = sum(cellfun(@(c) res.conditions.(c).boxes, names));
                rows(end + 1, :) = {plants{p}, barriers{k}, modes{m, 1}, ...
                    word{res.result + 1}, strjoin(failed', ','), boxes, t}; %#ok<AGROW>
            end
        end
    end
    T = cell2table(rows, 'VariableNames', ...
        {'plant', 'barrier', 'input', 'verdict', 'failed', 'boxes', 'seconds'});
    if nargout == 0
        disp(T)
    end
end

function check(net, f, controller, plant, b, res)
    % The derivative condition at a grid of states, or at the counterexample
    [A, B] = meshgrid(linspace(-b, b, 200)); X = [A(:)'; B(:)'];
    c = res.conditions.derivative;
    if c.result == 0
        X = c.counterexample;
    end
    [h, J] = NNEnclosure(net).valueAndJacobian(X);
    J = reshape(J, size(X));
    worst = inf;
    for i = find(h >= 0)
        x = X(:, i); g = J(:, i)';
        if ~strcmp(plant, 'pendulum')
            s = g * f(x);
        elseif isempty(controller)
            s = max(g * f(x, -14), g * f(x, 14));
        else
            s = g * f(x, controller(x));
        end
        worst = min(worst, s + h(i));
    end
    if (c.result == 1 && worst < -1e-9) || (c.result == 0 && worst >= 0)
        error('A verdict disagrees with the direct evaluation');
    end
end
