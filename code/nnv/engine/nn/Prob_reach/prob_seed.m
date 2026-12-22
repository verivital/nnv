function restore = prob_seed(seed)
% prob_seed - seed the random generator until the returned object is cleared
%
% With an empty seed the current generator is used as it is.
    if isempty(seed)
        restore = [];
    else
        state = rng;
        restore = onCleanup(@() rng(state));
        rng(seed);
    end
end
