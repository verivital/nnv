function T = benchmark_KAN(step)
% T = benchmark_KAN(step)
%
% Robustness queries on two trained KANs, with every NNV method.
%   step: use every step-th of the 60 queries per network (default 1)
%   T:    table with verdict counts, wrong verdicts and mean time per query
%
% 'wrong' counts contradictions with the verdicts of an independent
% implementation (Wooding and Johnson, ICLR 2027) and must be 0.

    if nargin < 1
        step = 1;
    end
    folder = fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'KAN');
    queries = load(fullfile(folder, 'annulus_queries.mat'));
    % name, reachMethod, SplitKnots, networks it applies to
    configs = {'abs-dom', 'abs-dom', false, {'annulus_pwl', 'annulus_cubic'}
               'approx-star', 'approx-star', false, {'annulus_pwl', 'annulus_cubic'}
               'approx-star, split', 'approx-star', true, {'annulus_cubic'}
               'exact-star', 'exact-star', [], {'annulus_pwl'}};
    rows = cell(0, 7);
    names = fieldnames(queries);
    for n = 1:numel(names)
        q = queries.(names{n});
        net = load_KAN_from_mat(fullfile(folder, 'networks', [names{n} '.mat']));
        use = 1:step:size(q.lb, 2);
        for c = 1:size(configs, 1)
            if ~any(strcmp(names{n}, configs{c, 4}))
                continue
            end
            for i = 1:numel(net.Layers)
                net.Layers{i}.SplitKnots = configs{c, 3};
            end
            opt = struct('reachMethod', configs{c, 2});
            r = zeros(1, numel(use));
            t = tic;
            for i = 1:numel(use)
                k = use(i);
                [~] = evalc('r(i) = net.verify_robustness(Star(q.lb(:, k), q.ub(:, k)), opt, q.label(k));');
            end
            t = toc(t) / numel(use);
            truth = q.reference(use);
            wrong = nnz((r == 1 & truth == 0) | (r == 0 & truth == 1));
            rows(end + 1, :) = {names{n}, configs{c, 1}, nnz(r == 1), nnz(r == 0), ...
                nnz(r == 2), wrong, t}; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', ...
        {'network', 'method', 'robust', 'not_robust', 'unknown', 'wrong', 'seconds'});
    if nargout == 0
        disp(T)
    end
    if any(T.wrong)
        error('A verdict contradicts its reference');
    end
end
