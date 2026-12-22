function restore = prob_seed(seed, stream)
% prob_seed - seed the random generator until the returned object is cleared
%
% With an empty seed the current generator is used as it is. Every use of a seed has
% its own stream (1 verify, 2 training, 3 certification, 4 scenario). Otherwise a set
% built with a seed would be certified with the draws it was built from when the seed
% is reused.
    if isempty(seed)
        restore = [];
    else
        state = rng;
        restore = onCleanup(@() rng(state));
        rng(mod(double(seed) + stream*1013904223, 2^32));
    end
end
