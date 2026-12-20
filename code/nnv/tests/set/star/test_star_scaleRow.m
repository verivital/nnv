% The outer zonotope should retain the unscaled first coordinate.
I = Star([2;4], [4;6]);
S = I.scaleRow(2, 0.5);
[lb, ub] = S.estimateBounds();
assert(isequal(lb, [2;2]) && isequal(ub, [4;3]), ...
    'Scaling one row changed the outer zonotope bounds incorrectly');
