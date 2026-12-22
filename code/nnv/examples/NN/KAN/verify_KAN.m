%% Verify a Kolmogorov-Arnold network (KAN)
% Loads a trained KAN classifier, compares reachable sets, and proves or refutes
% robustness. Run startup_nnv first.

folder = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN');

%% 1. Load networks
% The same classifier with cubic splines and with piecewise linear ones. Build
% your own layers with KANLayer(coefs, grid, order, baseWeights), or export an
% efficient-kan or pykan model from Python with n2v (see README.md).
cubic = load_KAN_from_mat(fullfile(folder, 'networks', 'annulus_cubic.mat'));
pwl = load_KAN_from_mat(fullfile(folder, 'networks', 'annulus_pwl.mat'));

%% 2. Reachable sets
x = [0.1; -0.05];
X = Star(x - 0.05, x + 0.05);

R = cubic.reach(X, struct('reachMethod', 'approx-star'));
printRange('cubic, one star', R);

for i = 1:numel(cubic.Layers)
    cubic.Layers{i}.SplitKnots = true;       % split the inputs at the spline knots
end
R = cubic.reach(X, struct('reachMethod', 'approx-star'));
printRange('cubic, split at the knots', R);

R = pwl.reach(X, struct('reachMethod', 'exact-star'));
printRange('piecewise linear, exact', R);

%% 3. Robustness
% Is the class of x certain in a box around it? 1 = yes, 0 = no, 2 = unknown
[~, target] = max(pwl.evaluate(x));
for r = [0.05 0.5]
    res = pwl.verify_robustness(Star(x - r, x + r), struct('reachMethod', 'exact-star'), target);
    fprintf('radius %.2f: robust = %d\n', r, res);
end

function printRange(name, R)
    lo = inf(R(1).dim, 1); hi = -lo;
    for i = 1:numel(R)
        [a, b] = R(i).getRanges();
        lo = min(lo, a); hi = max(hi, b);
    end
    fprintf('%-28s %3d star(s), y1 in [%.3f, %.3f], y2 in [%.3f, %.3f]\n', ...
        name, numel(R), lo(1), hi(1), lo(2), hi(2));
end
