% The 1-D tanh image is exactly the interval between its endpoint values.
inputSet = Star(2, 3);
expected = tanh([2, 3]);
tol = 1e-8;

for relaxFactor = [0, 0.5, 1]
    outputSet = TanSig.reach(inputSet, 'relax-star-area', [], relaxFactor);
    [lb, ub] = outputSet.getRange(1);
    assert(lb <= expected(1) + tol && ub >= expected(2) - tol, ...
        'Relaxed-star tanh reachability excluded reachable values.');
    assert(lb >= -1 - tol && ub <= 1 + tol, ...
        'Relaxed-star tanh bounds lie outside the activation range.');
end
