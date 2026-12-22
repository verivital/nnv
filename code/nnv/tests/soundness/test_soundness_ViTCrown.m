% test_soundness_ViTCrown
% Bounds of ViTCrown on small op graphs, against sampled values
% To run: results = runtests('test_soundness_ViTCrown')

addpath(fullfile(nnvroot, 'code', 'nnv', 'examples', 'Transformer', 'ViT_VNNCOMP2023'));

%% Test 1: An overflow in the first pass does not end in a false proof
% The interval bound of a - b is wide, so exp(a - b) overflows at first. The refined
% bounds know that a - b = 0, and everything is finite in the end. The overflow must
% not touch the other branch: the output is 1 - relu(3*relu(x2 + 1) - 1), down to -4.
ops = overflowing(1);
lb = [-1; -1]; ub = [1; 1];
[cl, cu] = ViTCrown.refineBounds(ops, lb, ub, 2);
checkBoxes(ops, lb, ub, cl, cu);
low = ViTCrown.backwardCROWN(ops, lb, ub, cl, cu, 1);
assert(~(low > -4 + 1e-6), 'lower bound %g, but the output reaches -4', low);

%% Test 2: Boxes that stay infinite are reported
% Here a - b really reaches 2000, so no refinement can repair the overflow.
ops = overflowing(-1);
lb = [-1; -1]; ub = [1; 1];
[cl, cu] = ViTCrown.refineBounds(ops, lb, ub, 2);
assert(~ViTCrown.allFinite(cl, cu));
assert(ViTCrown.allFinite({[1; 2]; 3}, {[4; 5]; 6}));
assert(~ViTCrown.allFinite({[1; NaN]}, {[4; 5]}));

%% Test 3: Product of an overflowing and a vanishing factor
ops = {struct('type', 'input', 'in', [], 'dim', 4, 'mat', []), ...
       ViTCrown.affineOp(1, sparse([1 0 0 0; 0 1 0 0]), [0; 0], [2 1]), ...
       ViTCrown.affineOp(1, sparse([0 0 1 0; 0 0 0 1]), [0; 0], [2 1]), ...
       struct('type', 'eprod', 'in', [2 3], 'dim', 2, 'mat', [2 1])};
[cl, cu] = ViTCrown.forwardIBP(ops, [1; 1; 0; 2], [Inf; 3; 0; 4]);
assert(cl{4}(1) <= 0 && cu{4}(1) == Inf);
assert(cl{4}(2) <= 2 && cu{4}(2) >= 12 && cu{4}(2) - cl{4}(2) < 10 + 1e-9);

%% Test 4: Large terms that cancel
% (x + 1e17) - 1e17 + 1 is computed as 1 in double precision, x + 1 reaches 0.
ops = {struct('type', 'input', 'in', [], 'dim', 1, 'mat', []), ...
       ViTCrown.affineOp(1, 1, 1e17, [1 1]), ViTCrown.affineOp(2, 1, 1 - 1e17, [1 1])};
[cl, cu] = ViTCrown.forwardIBP(ops, -1, 1);
assert(cl{3} <= 0 && cu{3} >= 2);
assert(ViTCrown.backwardCROWN(ops, -1, 1, cl, cu, 1) <= 0);

%% Test 5: Optimised slopes keep the bound sound
ops = overflowing(1);
lb = [-1; -1]; ub = [1; 1];
[cl, cu] = ViTCrown.refineBounds(ops, lb, ub, 2);
low = ViTCrown.optimizeAlpha(ops, lb, ub, cl, cu, 1, struct('nIter', 5));
assert(isfinite(low) && low <= -4 + 1e-6 && low > -4.1);

%% Test 6: Softmax of very small scores
% Both probabilities are 0.5, but the sum of the exponentials is 2.5e-14. The output
% 0.25 - p is -0.25 for every input.
ops = softmaxOps(-32);
for r = [0 0.1 2]
    [cl, cu] = ViTCrown.forwardIBP(ops, -r, r);
    checkBoxes(ops, -r, r, cl, cu);
    low = ViTCrown.backwardCROWN(ops, -r, r, cl, cu, 1);
    assert(low <= -0.25 + 1e-9, 'lower bound %g', low);
    assert(r > 0 || low > -0.26);
end

%% Test 7: Softmax of very large and very small scores
% The square of the sum of the exponentials leaves the range of double, the bounds do not.
for c = [-600 -360 -180 180 356 600]
    ops = softmaxOps(c);
    [cl, cu] = ViTCrown.forwardIBP(ops, -2, 2);
    checkBoxes(ops, -2, 2, cl, cu);
    for sgn = [1 -1]                  % the output is -0.25, its negative 0.25
        low = ViTCrown.backwardCROWN(ops, -2, 2, cl, cu, sgn);
        assert(~(low > -0.25*sgn + 1e-9), 'scores %g: lower bound %g', c, low);
    end
    % lower bound of 1/T alone, against its smallest value
    low = ViTCrown.backwardCROWN(ops, -2, 2, cl, cu, 1, [], [], [], 5);
    assert(~(low > exp(-c - 2)/2*(1 + 1e-9)), 'scores %g: 1/T', c);
end

%% Test 8: Bounds given in single precision, as load_vnnlib does
% The output is -2^-22 at the only point of the box.
ops = {struct('type', 'input', 'in', [], 'dim', 3, 'mat', []), ...
       ViTCrown.affineOp(1, [-8 -2^-21 8], 2^-22, [1 1])};
x = single([1; 1; 1]);
[cl, cu] = ViTCrown.forwardIBP(ops, x, x);
assert(isa(cl{2}, 'double') && cl{2} <= -2^-22 && cu{2} >= -2^-22);
low = ViTCrown.backwardCROWN(ops, x, x, cl, cu, 1);
assert(isa(low, 'double') && low <= -2^-22);

function ops = softmaxOps(c)
    % 0.25 - p, with p the first of two equal softmax values of the scores x + c
    ops = {struct('type', 'input', 'in', [], 'dim', 1, 'mat', []), ...
           ViTCrown.affineOp(1, [1; 1], [c; c], [2 1]), ...
           struct('type', 'exp', 'in', 2, 'dim', 2, 'mat', [2 1]), ...
           ViTCrown.affineOp(3, [1 1], 0, [1 1]), ...
           struct('type', 'reciprocal', 'in', 4, 'dim', 1, 'mat', [1 1]), ...
           ViTCrown.affineOp(5, [1; 1], [0; 0], [2 1]), ...
           struct('type', 'eprod', 'in', [3 6], 'dim', 2, 'mat', [2 1]), ...
           ViTCrown.affineOp(7, [-1 0], 0.25, [1 1])};
end

function ops = overflowing(s)
    % a = 1000*x1, b = s*1000*x1, and 1 - relu(3*relu([0 1]*[exp(a - b); x2] + 1) - 1).
    % The interval bound of the exponential is Inf, and 0*Inf = NaN.
    ops = {struct('type', 'input', 'in', [], 'dim', 2, 'mat', []), ...
           ViTCrown.affineOp(1, [1000 0; s*1000 0; 0 1], zeros(3, 1), [3 1]), ...
           ViTCrown.affineOp(2, [1 -1 0], 0, [1 1]), ...
           struct('type', 'exp', 'in', 3, 'dim', 1, 'mat', [1 1]), ...
           ViTCrown.affineOp(2, [0 0 1], 0, [1 1]), ...
           struct('type', 'concat', 'in', [4 5], 'dim', 2, 'mat', [2 1]), ...
           ViTCrown.affineOp(6, [0 1], 1, [1 1]), ...
           struct('type', 'relu', 'in', 7, 'dim', 1, 'mat', [1 1]), ...
           ViTCrown.affineOp(8, 3, -1, [1 1]), ...
           struct('type', 'relu', 'in', 9, 'dim', 1, 'mat', [1 1]), ...
           ViTCrown.affineOp(10, -1, 1, [1 1])};
end

function checkBoxes(ops, lb, ub, cl, cu)
    X = lb + (ub - lb).*[rand(numel(lb), 200), eye(numel(lb)), 1 - eye(numel(lb)), ones(numel(lb), 1)];
    for i = 1:size(X, 2)
        [~, val] = ViTCrown.evalOps(ops, X(:, i));
        for k = 1:numel(ops)
            assert(all(val{k} >= cl{k} - 1e-6 & val{k} <= cu{k} + 1e-6), ...
                'op %d (%s) leaves its box', k, ops{k}.type);
        end
    end
end
