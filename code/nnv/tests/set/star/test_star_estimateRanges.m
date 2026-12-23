function tests = test_star_estimateRanges
    tests = functiontests(localfunctions);
end

function test_missing_predicate_bounds_use_constraints(testCase)
    S = Star([0 1], [1; -1], [3; -2]);

    [lb, ub] = S.estimateRanges();

    verifyEqual(testCase, lb, 2, 'AbsTol', 1e-8);
    verifyEqual(testCase, ub, 3, 'AbsTol', 1e-8);
end
