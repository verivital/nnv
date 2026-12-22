function [fval, exitflag, x] = lpsolver(f, A, b, Aeq, Beq, lb, ub, lp_solver, opts)
    % DIAGNOSTIC (gated): count every LP solve into a global, dumped by the reach instrumentation.
    if ~isempty(getenv('NNV_LP_COUNT')), global NNV_LP_N; if isempty(NNV_LP_N), NNV_LP_N=0; end; NNV_LP_N=NNV_LP_N+1; end %#ok<TLEV>
    % common function for all linear programming problems
    % x is the minimiser, and opts is 'normal', 'emptySet' or 'full' (see cone_lp)
    % for now we will set linprog with default options to solve every task,
    % seems to be faster than glpk or yalmip, and if it fails, we try glpk
    % (glpk seems a little more robust than linprog, fails less)
    % But if users prefer other solvers, we can allow them to use those.
    % The other default one is glpk (installed with NNV setup), the other
    % option will be to use yalmip and let users specify the solver they
    % want to use and call yalmip from this function

    if ~exist('lp_solver', 'var') || ~isempty(Aeq) || ~isempty(Beq)
        lp_solver = 'linprog'; % default solver, sometimes fails with mpt, so glpk as backup
    end

    if ~exist('optimoptions', 'file')
        lp_solver = 'glpk'; % no optimoptions, so no linprog
    end

    if ~exist('opts', 'var')
        opts = 'normal';
    elseif ~ismember(opts, {'emptySet', 'full'})
        opts = 'normal';
    end

    dataType = class(f);

    if strcmp(dataType, "gpuArray") || isa(A, "gpuArray") % ensure it is not a gpuArray
        f = gather(f); A = gather(A); b = gather(b); lb = gather(lb);
        Aeq = gather(Aeq); Beq = gather(Beq); ub = gather(ub);
    end

    % box-only fast path: an LP whose inequality matrix is empty or all-zero (and no
    % equality constraints) over a finite box predicate has the closed-form optimum
    % sum_i min(f_i*lb_i, f_i*ub_i) -- no solver call needed. NNV's Star.getRange/getMin/
    % getMax over a box predicate produce exactly these (a single benchmark, cifar100
    % resnet, issues ~13.5k of them per instance, all with nnz(A)=0). The all-zero rows
    % impose 0 <= b, vacuous iff every b >= 0 (guarded below); otherwise fall through.
    % SOUND: the box optimum is exact (each coordinate optimizes independently over [lb,ub])
    % and linprog returns the identical value -- this only skips the redundant solver call.
    if (isempty(A) || nnz(A) == 0) && isempty(Aeq) && isempty(Beq) && ~isempty(f) ...
            && ~isempty(lb) && ~isempty(ub) && all(isfinite(lb(:))) && all(isfinite(ub(:))) ...
            && (isempty(b) || all(double(b(:)) >= 0))
        ff = double(f(:)); llb = double(lb(:)); uub = double(ub(:));
        fval = sum(min(ff .* llb, ff .* uub));   % min of f'x over the box (linprog minimizes)
        x = llb; x(ff < 0) = uub(ff < 0);
        exitflag = "l1";                          % match the linprog success exitflag
        return;
    end

    % Solve only for the predicates that f depends on. The result is the same, see
    % cone_lp. Pass opts = 'full' or set NNV_CONE_LP=0 to solve the complete LP.
    if ~strcmp(opts, 'full') && nargout < 3 && numel(f) > 16 && ~isempty(A) ...
            && isempty(Aeq) && isempty(Beq) && size(A, 2) == numel(f) ...
            && ismember(lp_solver, {'linprog', 'glpk', 'gurobi'}) && ~strcmp(getenv('NNV_CONE_LP'), '0')
        [fval, exitflag] = cone_lp(f, A, b, lb, ub, lp_solver);
        if ~isempty(exitflag), return; end
    end

    if isempty(A)
        A = zeros(length(b), 'like', b);
    end

    if isempty(f)
        f = zeros(length(b),1, 'like', b);
    end

    dataType = class(f); 

    if strcmp(dataType, "single") || isa(A, "single") % ensure variables are all of type double
        f = double(f); A = double(A); b = double(b); lb = double(lb);
        Aeq = double(Aeq); Beq = double(Beq); ub = double(ub); 
    end
    
    if strcmp(lp_solver, 'gurobi') % no backup solver, should be better than the others
        % Create gurobi model
        model.obj = f; % objective function
        model.A = [sparse(A); sparse(Aeq)]; % A must be sparse
        model.sense = [repmat('<',size(A,1),1); repmat('=',size(Aeq,1),1)];
        model.rhs = full([b(:); Beq(:)]); % rhs must be dense
        if ~isempty(lb)
            model.lb = lb;
        else
            model.lb = -inf(size(model.A,2),1); % default lb for MATLAB is -inf
        end
        if ~isempty(ub)
            model.ub = ub;
        end
        % Define solver parameters
        params = struct; % for now, leave default options/params
        params.OutputFlag = 0; % no display
        % params.OptimalityTol = 1e-09;
        % params.FeasibilityTol = 1e-09;
        result = gurobi(model, params);
        fval = result.objval; % get fval value from results
        x = result.x;
        % get exitflag and match those of linprog for easier parsing
        if strcmp(result.status,'OPTIMAL')
            exitflag = "l1"; % converged to a solution
        elseif strcmp(result.status,'UNBOUNDED')
            exitflag = "l-5"; % problem is unbounded
        elseif strcmp(result.status,'ITERATION_LIMIT')
            exitflag = "l-2"; % maximum number of iterations reached
        else
            exitflag = "l-2"; % no feasible point found
        end

    % Solve using linprog (glpk as backup)
    elseif strcmp(lp_solver, 'linprog')
        options = optimoptions('linprog', 'Display','none'); 
        options.OptimalityTolerance = 1e-10; % set tolerance
        % first try solving using linprog
        [x, fval, exitflag, ~] = linprog(f, A, b, Aeq, Beq, lb, ub, options);
        % found (1), not feasible point found (-2), infeasible (-5)
        % SOUNDNESS HARDENING: only trust linprog's exitflag directly when it is a
        % DEFINITIVE result -- success (1) or PROVEN-infeasible (-5). exitflag -2
        % ("No feasible point found") is a numerical/iteration GIVE-UP, NOT a proof of
        % infeasibility, so it must NOT be accepted as an emptySet certificate on its own
        % (the old code short-circuited the glpk cross-check for `-2 && emptySet`). A
        % give-up on a large/near-degenerate but FEASIBLE LP would then be reported EMPTY,
        % which Star.isEmptySet maps to "robust" -> a possible false UNSAT (-150 direction).
        % Now -2 always falls through to the glpk backup: EMPTY is certified only when both
        % solvers agree infeasible (or glpk proves it); if glpk also can't decide it errors
        % -> caught upstream as `unknown`. This can only convert a possibly-wrong robust into
        % unknown, NEVER create a false sat. (Equality-constrained LPs still error->unknown.)
        if ~( ismember(exitflag, [1, -5]) ) % trust only definitive linprog results; -2 -> glpk
            if ~isempty(Aeq) || ~isempty(Beq)
                error("Problem cannot be solved by linprog, and task not supported by glpk.")
            else
                [x, fval, exitflag, ~] = glpk(f, A, b, lb, ub);
                if ~ismember(exitflag, [2, 5, 3, 4, 110]) % feasible (2), optimal (5), not feasible (3, 4, 110)
                    error("LP solver error. Task failed to be solved by linprog and glpk. GLPK exitflag = " + string(exitflag));
                end
                exitflag = "g" + string(exitflag); % e.g. g2 or g5
            end
        else
            exitflag = "l" + string(exitflag); % e.g. l1 
        end

    % solve using glpk (linprog as backup)
    elseif strcmp(lp_solver, 'glpk')
        [x, fval, exitflag, ~] = glpk(f, A, b, lb, ub);
        if ~ismember(exitflag, [2, 5, 3, 4, 110]) % feasible (2), optimal (5), not feasible (3, 4, 110)
            options = optimoptions('linprog', 'Display','none'); 
            options.OptimalityTolerance = 1e-10; % set tolerance
            % first try solving using linprog
            [x, fval, exitflag, ~] = linprog(f, A, b, Aeq, Beq, lb, ub, options);
            if ~ismember(exitflag, [1,-2, -5]) % found (1), not feasible point found (-2), infeasible (-5)
                error("Problem cannot be solved by linprog, and task not supported by glpk. LINPROG exitflag = " + string(exitflag));
            end
            exitflag = "l" + string(exitflag); % e.g. l1 
        else
            exitflag = "g" + string(exitflag); % e.g. g5
        end

    else % Try using yalmip with defined solver, much slower in our tests
        ops = sdpsettings('solver',lp_solver, 'verbose', 0);
        x = sdpvar(length(stars(rs).predicate_lb),1);
        if isempty(Aeq) && isempty(Beq)
            if isempty(lb) && isempty(ub)
                constraints = A*x <= b;
            else
                constraints = [A*x <= b, lb <= x , x <= ub];
            end
        else
            constraints = [A*x <= b, Aeq*x == Beq, lb <= x , x <= ub];
        end
        diagnostics = optimize(constraints, f*x, ops);
        if diagnostics.problem == 0
            x = value(x);
            fval = f*x;
            exitflag = "l1"; % treat it as an optimal solution found with linprog
        else
            error('YALMIP solver thinks it is infeasible or it ran into an error.')
        end
        
    end
end