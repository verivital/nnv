function [status, info] = gpu_bab_relu_split_batched(ops, x_lb, x_ub, trueLabel, nClasses, opts)
% GPU_BAB_RELU_SPLIT_BATCHED  Batched-DFS ReLU-split branch-and-bound for FC+ReLU nets --
%   the GPU-saturating refinement of gpu_bab_relu_split. The serial version bounds ONE BaB
%   node per CROWN pass, so on the GPU the device is idle at batch=1. This keeps a STACK of
%   BaB nodes and, each round, pops a BATCH of up to maxFrontier of them and bounds them in
%   ONE gpu_bab_crown_spec call -- the B columns are nodes that share the input box but
%   partition the unstable neurons via per-relu fixing clamps. A LIFO stack keeps the search
%   depth-first (bounded live set + fast early termination on the convex barrier, like the
%   serial DFS) while the GPU still processes B nodes per kernel.
%
%   [status, info] = GPU_BAB_RELU_SPLIT_BATCHED(ops, x_lb, x_ub, trueLabel, nClasses, opts)
%     status : 'robust' | 'unsafe' (info.cex misclassifies) | 'unknown' (budget/barrier)
%     opts (all optional):
%       .precision   'single'(default)|'double'
%       .maxNodes    20000  total BaB nodes bounded before giving up (unknown)
%       .maxFrontier 512    nodes bounded per batched GPU call (the GPU batch width)
%       .maxStack    200000 live-stack cap (memory guard -> unknown if exceeded)
%       .margin      0      FP-soundness slack: require every spec margin > margin
%       .nSample     16     random samples per round for the concrete cex search
%       .rootTight   true   compute the TIGHT intermediate bounds ONCE at the root
%                           (gpu_bab_crown_tight) and reuse them -- clamped per node -- for
%                           every batched bound, instead of the loose per-node IBP forward.
%                           Tight bounds at batched speed; set false for the old IBP path.
%
%   SOUNDNESS (sound-or-unknown; identical guarantees to gpu_bab_relu_split's IBP-clamped
%   path -- the bounding is bound-for-bound the same, just batched over node columns):
%     * each node is the input box plus a set of ReLU fixings; a split's active/inactive
%       children PARTITION that neuron (z>=0 or z<0), so 'robust' is returned only when the
%       stack empties with EVERY popped node certified (all spec margins > margin);
%     * clamping l up (active) / u down (inactive) is a sound, tighter bound on the child's
%       sub-domain, so each node's CROWN margin is a valid lower bound there;
%     * 'unsafe' only from a CONCRETE misclassifying input on the ORIGINAL box;
%     * 'unknown' on the node/stack budget, or when a popped node is undecided yet has no
%       unstable unfixed neuron left to split (the convex-relaxation barrier).
%   FC+ReLU only: conv/pool/normaffine need the tight intermediate bounds of
%   gpu_bab_relu_split (intermediate='tight'); the IBP-clamped bounding here would be
%   unsound for them, so we refuse loudly.

    if nargin < 6, opts = struct(); end
    precision   = i_get(opts, 'precision', 'single');
    maxNodes    = i_get(opts, 'maxNodes', 20000);
    maxFrontier = i_get(opts, 'maxFrontier', 512);
    maxStack    = i_get(opts, 'maxStack', 200000);
    margin      = cast(i_get(opts, 'margin', 0), precision);
    nSample     = i_get(opts, 'nSample', 16);
    rootTight   = i_get(opts, 'rootTight', true);   % root-tight intermediate-bound reuse (#1 tightness lever)
    alphaIter   = i_get(opts, 'alphaIter', 0);      % alpha-CROWN slope-opt iters per node bound (0 = off; FC + conv/DAG)
    alphaLr     = i_get(opts, 'alphaLr', 0.2);
    betaIter    = i_get(opts, 'betaIter', 0);       % beta-CROWN split-dual iters (>0 -> JOINT alpha+beta; FC + conv/DAG via TIER-2)
    sharedSlopes = i_get(opts, 'sharedSlopes', false); % FC-only nets: bound the nodes like DAG nets, with the root's alpha slopes and BaBSR scores
    betaFrontier = i_get(opts, 'betaFrontier', 8);  % TIER-2: undec nodes per autodiff alpha+beta chunk (small; OOMs past ~8 on cifar)
    % SANITIZE betaFrontier: it is used as a colon step (1:betaFrontier:nu0) and to slice undec, and it
    % is reachable from an env override (NNV_CONV_BETA_FRONTIER -> str2double -> NaN on a bad value). A
    % non-integer/0/NaN/non-scalar would error on the index/step -> force a finite scalar integer >= 1.
    if ~isscalar(betaFrontier) || ~isfinite(betaFrontier) || betaFrontier < 1, betaFrontier = 8; else, betaFrontier = floor(double(betaFrontier)); end
    bindingSpec = i_get(opts, 'bindingSpec', false);% binding-spec BaBSR branching (F0 floor; split-CHOICE only, never the certified bound)
    if islogical(bindingSpec), bindingSpec = double(bindingSpec); end

    % Supported ops: affine/relu (FC) + conv/normaffine/avgpool/add (SEQUENTIAL + residual-DAG
    % conv nets). The batched bounding (gpu_bab_crown_spec_dag) is sound for these -- conv/BN/
    % avgpool/add are LINEAR (exact interval forward + exact adjoint backward; 'add' routes its
    % backward coefficient unchanged to both summands, gpu_bab_crown_spec_dag handles the DAG via
    % op.src/op.inputs), only ReLU is relaxed. 'maxpool' is now batched too (gpu_bab_crown_spec_dag
    % i_maxpool_backward_batched: sound CROWN window relaxation, lower-direction; soundFP32 emit
    % refused so the FP64 confirm handles sound-emit).
    supported = {'affine','relu','conv','normaffine','avgpool','maxpool','add','concat','product'};
    badIdx = find(cellfun(@(o) ~any(strcmp(o.type, supported)), ops), 1);
    if ~isempty(badIdx)
        error('gpu_bab_relu_split_batched:unsupportedOp', ...
            'op "%s" unsupported (affine/relu/conv/normaffine/avgpool/maxpool/add/concat/product only).', ops{badIdx}.type);
    end

    nOps    = numel(ops);
    reluIdx = find(cellfun(@(o) strcmp(o.type, 'relu'), ops));
    % alpha/beta-CROWN node bounding (gpu_bab_crown_alpha_fix / _alpha_beta) is FC-only
    % (affine/relu); for conv/normaffine/avgpool nets fall back to the (root-tight) CROWN bound
    % so we never mis-bound.
    % alpha/beta route: FC (affine/relu) -> alpha_fix/alpha_beta; DAG (conv/normaffine/avgpool/add)
    % -> gpu_bab_crown_alpha_dag (alpha+beta over the full DAG). maxpool/concat/product have no
    % batched alpha backward yet -> disable alpha/beta there (sound: falls back to the fixed-slope
    % gpu_bab_crown_spec_dag, which DOES handle concat/product; alpha-McCormick is a follow-on).
    if (alphaIter > 0 || betaIter > 0) && any(cellfun(@(o) any(strcmp(o.type, {'maxpool','concat','product'})), ops))
        alphaIter = 0; betaIter = 0;
    end
    % SPEC: argmax-robustness (default) builds C internally; a general-halfspace caller passes
    % opts.spec = struct('C',C,'g',g,'rowGroups',{rows-per-disjunct}). The node certification then
    % generalises "all margins > 0" to "every unsafe DISJUNCT has SOME row G_i*y-g_i > 0" (the
    % output avoids every unsafe polytope). argmax is the special case: each margin is its own
    % single-row disjunct, so the disjunctive test reduces EXACTLY to all-margins>0.
    spec = i_get(opts, 'spec', []);
    if isempty(spec)
        C = -eye(nClasses, precision);
        C(:, trueLabel) = C(:, trueLabel) + 1;
        C(trueLabel, :) = [];
        gOff = zeros(size(C,1), 1, precision);
        rowGroups = num2cell(1:size(C,1));
    else
        C = cast(spec.C, precision); gOff = cast(spec.g(:), precision); rowGroups = spec.rowGroups;
    end
    doCex = isempty(spec);             % i_find_cex is argmax (misclassification) only; skip for halfspace
    info = struct('nodes', 0, 'rounds', 0, 'maxStack', 1, 'cex', [], 'cexLabel', []);

    % concrete counterexample on the whole box first (cheap falsification; argmax only)
    if doCex
        [cex, lab] = i_find_cex(ops, x_lb, x_ub, trueLabel, nSample, precision);
        if ~isempty(cex)
            status = 'unsafe'; info.cex = cex; info.cexLabel = lab; return;
        end
    end

    % --- root: bound the un-split network once; certify, or seed the stack from its split.
    % With rootTight (default), compute the TIGHT intermediate bounds ONCE here via a backward
    % CROWN pass over the full box (gpu_bab_crown_tight) and reuse them -- clamped per node --
    % for every batched bound below. This gives tight bounds (vs the loose per-node IBP) at
    % batched speed (vs recomputing the tight pass per node). Falls back to the IBP forward
    % when rootTight is off. ---
    rootBounds = []; alphaRoot = {}; vmag = {};
    % M3b SOUNDNESS: rootSound tracks whether the mRoot ACTUALLY certified at line ~153 was outward-
    % widened. double is always FP-sound; single is sound only if crown_tight applied its widening
    % (its 8th `soundFP32` output) AND no un-widened override (amort-alpha) replaced mRoot afterward.
    % info.soundFP32 ANDs this in, so the emit gate can never trust an un-widened root margin.
    rootSound = ~strcmp(precision, 'single');
    if rootTight
        [mRoot, rtL, rtU, ~, ~, ~, ~, rootCtSound] = gpu_bab_crown_tight(ops, x_lb, x_ub, C, precision, cell(nOps,1));
        mRoot = gather(mRoot(:));
        rootBounds = struct('preL', {rtL}, 'preU', {rtU});
        % SOUND-FP32 (M3b): compute the DOUBLE value-magnitude majorant ONCE at the root (the input
        % box is FIXED across BaB nodes; only ReLU fixings change), threaded to every spec_dag bound
        % below so the GPU-single margins are sound-widened -> the BaB can EMIT (no FP64 confirm).
        % crown_tight already widens mRoot itself (its own internal vmag). Gated + fail-closed.
        % opts.soundFP32 (true/false from the caller) OVERRIDES the env; [] -> env default. Lets the
        % caller run an UNSOUND screen and a SOUND emit-attempt in one process (run_vnncomp_instance).
        reqSound = i_get(opts, 'soundFP32', []);
        if isempty(reqSound), reqSound = ~isempty(getenv('NNV_SOUND_FP32_TIGHT')); end
        % The single-precision root margin is sound ONLY if crown_tight actually widened it
        % (rootCtSound). crown_tight self-gates its widening on the env, so a caller passing
        % opts.soundFP32=true with the env UNSET gets rootCtSound=false -> rootSound stays false ->
        % no emit (fail-closed: the override/env divergence cannot yield a false unsat).
        if strcmp(precision, 'single')
            rootSound = reqSound && rootCtSound;
        end
        if strcmp(precision, 'single') && reqSound
            try
                [~, ~, vmag] = gpu_bab_ibp(ops, x_lb, x_ub, 'double');
                vmag = gpu_bab_tighten_vmag(vmag, rootBounds, ops, reluIdx);   % M3b-T: crown-tight majorant -> far smaller derr (IBP vmag blows up with depth)
            catch, vmag = {}; end
        end
        preL = cell(nOps,1); preU = cell(nOps,1);
        for r = 1:numel(reluIdx), k = reluIdx(r); preL{k} = gather(rtL{k}); preU{k} = gather(rtU{k}); end
        % NEURAL-METRIC log (read-only, env-gated NNV_LOG_METRICS, default-off): the activation pattern
        % (per-relu stable+/stable-/unstable counts + bound MAGNITUDE -> why derr is ~2.0) and the root spec
        % margin DISTRIBUTION (distance from the spec boundary). For the parameter-sweep feasibility diagnosis.
        if ~isempty(getenv('NNV_LOG_METRICS'))
            try
                mf = fopen(getenv('NNV_LOG_METRICS'), 'a');
                if mf > 0
                    totU = 0; maxMag = 0;
                    for r = 1:numel(reluIdx)
                        k = reluIdx(r); pl = double(preL{k}(:)); pu = double(preU{k}(:));
                        nU = sum(pl < 0 & pu > 0); nP = sum(pl >= 0); nM = sum(pu <= 0);
                        mg = max([0; abs(pl); abs(pu)]); totU = totU + nU; maxMag = max(maxMag, mg);
                        fprintf(mf, 'METRIC relu=%d width=%d stableActive=%d stableInactive=%d unstable=%d maxBoundMag=%.4g\n', ...
                            k, numel(pl), nP, nM, nU, mg);
                    end
                    mr = double(mRoot(:)); mrs = sort(mr);
                    p25 = mrs(min(numel(mrs), max(1, round(0.25*numel(mrs)))));
                    fprintf(mf, 'METRIC root totUnstable=%d maxBoundMag=%.4g specMargin: min=%.6g p25=%.6g med=%.6g max=%.6g nNeg=%d/%d\n', ...
                        totU, maxMag, min(mr), p25, median(mr), max(mr), sum(mr<0), numel(mr));
                    fclose(mf);
                end
            catch, end
        end
        % AMORTIZED alpha-CROWN: optimize alpha ONCE at the root (B=1, no per-node gradient memory)
        % and reuse the FIXED slopes for every BaB node via spec_dag -> LARGE frontier (the per-node
        % alpha autodiff OOMs past frontier ~8 on cifar). env NNV_AMORT_ALPHA = #root iters.
        % Populate the amortized root alpha whenever it will be USED: explicit NNV_AMORT_ALPHA, OR
        % betaIter/alphaIter>0 (TIER-2 warm-starts the per-node alpha+beta from these root slopes --
        % without a populated alphaRoot the 11th-arg warm-start is a no-op). Sound (alpha in [0,1]).
        ev = getenv('NNV_AMORT_ALPHA');
        if ~isempty(ev) || betaIter > 0 || alphaIter > 0
            nitR = str2double(ev); if isnan(nitR), nitR = 50; end
            try
                tRoot = tic;
                [mR2, ~, ~, ~, alphaRoot] = gpu_bab_crown_alpha_dag(ops, x_lb, x_ub, C, cell(nOps,1), reluIdx, precision, nitR, alphaLr, rootBounds);
                mRoot = gather(mR2(:));   % the root-alpha margin (tighter than min-area crown_tight)
                rootSound = false;        % M3b SOUNDNESS: gpu_bab_crown_alpha_dag applies NO FP32 outward widening, so this overwritten mRoot is NOT a sound bound -> never emit from it (the FP64 confirm still certifies these; a sound re-widening of the amortized root margin via spec_dag is a follow-on enhancement).
                if ~isempty(getenv('NNV_DEBUG_BAB'))
                    fprintf('[amort] root-alpha (%d it, %.1fs): margin min=%.6g median=%.6g (n=%d, frontier=%d)\n', ...
                        nitR, toc(tRoot), min(mRoot), median(mRoot), numel(mRoot), maxFrontier);
                end
            catch ME
                alphaRoot = {};
                if ~isempty(getenv('NNV_DEBUG_BAB')), fprintf('[amort] root-alpha errored: %s\n', ME.message); end
            end
        end
    else
        [mRoot, preL, preU] = i_bound_batch(ops, reluIdx, x_lb, x_ub, C, precision, cell(nOps,1), 1, [], 0, 0.2, 0, {});
    end
    info.nodes = 1;
    % M3b: the whole BaB is sound-FP32 iff vmag was computed (deep nodes use spec_dag+vmag) AND the
    % ROOT margin actually certified below was outward-widened (rootSound -- false if crown_tight did
    % not widen, or the amort-alpha override replaced mRoot with an un-widened margin). Downgraded
    % below if any deep batch used a non-sound-FP32 (alpha) path. Caller emits only when this is true.
    info.soundFP32 = ~isempty(vmag) && rootSound;
    if i_certify_dis(mRoot, gOff, rowGroups, margin)
        status = 'robust'; return;
    end
    % ---- SPEC REDUCTION (monotone-margin pruning) -------------------------------------------
    % Each spec's CROWN margin is MONOTONE non-decreasing down the BaB tree: a split only fixes a
    % ReLU / shrinks the box, which tightens (never loosens) the fixed-slope bound. So any unsafe
    % DISJUNCT already avoided at the root (some row margin > slack) is avoided at EVERY descendant
    % -- drop it and keep only the unproven rows. The per-node bound then costs O(#unproven specs)
    % not O(all specs); for cifar100 (99 argmax rows, root median margin ~6.5) that is a ~10-99x
    % cheaper bound. SOUND: the reference is the SAME fixed-slope no-fixings root bound the children
    % use (a guaranteed lower bound every descendant meets), so monotonicity holds exactly; a small
    % eps keeps borderline disjuncts in the BaB.
    if numel(rowGroups) > 1
        if ~isempty(rootBounds)
            mRef = gather(reshape(gpu_bab_crown_spec_dag(ops, x_lb, x_ub, C, precision, {}, rootBounds, alphaRoot, vmag), [], 1));   % M3b: widen the spec-reduction reference too
        else
            mRef = mRoot(:);                            % rootTight off: children use this same min-area bound
        end
        provenEps = cast(1e-3, precision);
        keepDisj = true(1, numel(rowGroups));
        for d = 1:numel(rowGroups)
            if any(mRef(rowGroups{d}) > margin + provenEps), keepDisj(d) = false; end  % avoided everywhere
        end
        if ~any(keepDisj)
            status = 'robust'; return;                  % every disjunct proven at the root
        end
        if ~all(keepDisj)
            keepRows = unique([rowGroups{keepDisj}], 'stable');
            remap = zeros(1, size(C,1)); remap(keepRows) = 1:numel(keepRows);
            C = C(keepRows, :); gOff = gOff(keepRows); mRoot = mRoot(keepRows);
            rowGroups = rowGroups(keepDisj);
            for d = 1:numel(rowGroups), rowGroups{d} = remap(rowGroups{d}); end
            if ~isempty(getenv('NNV_DEBUG_BAB'))
                fprintf('[spec-reduce] kept %d/%d rows, %d/%d disjuncts unproven at root\n', ...
                    numel(keepRows), numel(remap), numel(rowGroups), numel(keepDisj));
            end
        end
    end
    reluDim = zeros(1, nOps);
    for r = 1:numel(reluIdx), reluDim(reluIdx(r)) = size(preL{reluIdx(r)}, 1); end
    [sK, sJ, hasS] = i_pick_splits(reluIdx, preL, preU, cell(nOps,1), 1);
    if ~hasS
        status = 'unknown'; return;                 % root undecided, nothing to split
    end
    % Stack as per-relu fixing matrices fixStack{k} = int8(dim_k x cap), with a SHARED column
    % pointer M and amortized-doubling capacity. Pop/push then move only the pointer (no per-round
    % concat/delete), so each is O(B) not O(stack) -- the cell-array realloc made rounds slow to a
    % crawl (>17s) as the stack grew. int8 (fixings are -1/0/+1) keeps the live set ~8x smaller.
    cap = max(1024, 4 * maxFrontier);
    fixStack = cell(nOps, 1);
    for r = 1:numel(reluIdx), k = reluIdx(r); fixStack{k} = zeros(reluDim(k), cap, 'int8'); end
    fixStack{sK}(sJ, 1) =  int8(1);                 % active child
    fixStack{sK}(sJ, 2) = -int8(1);                 % inactive child
    M = 2;

    % --- batched DFS over the node stack ---
    dbgBab = ~isempty(getenv('NNV_DEBUG_BAB'));
    % M-A1: honest phase timing. Bare tic/toc around a gpuArray op measures kernel LAUNCH time, not
    % run time (the async lie) -- deferred bound-kernel time otherwise lands in whichever bucket next
    % hits a gather, so the [pop bound pick cex push] split is fiction. In debug mode on the GPU path
    % only, fence each phase boundary with wait(dbgD) so the time lands in the correct bucket. dbgD is
    % [] (no fence, byte-identical) in production and on the CPU path -- wait drains the pipeline and
    % must never serialize a real run.
    dbgD = [];
    if dbgBab && canUseGPU()
        try, dbgD = gpuDevice; catch, dbgD = []; end
    end
    dbgEvery = str2double(getenv('NNV_BAB_DBG_EVERY')); if isnan(dbgEvery) || dbgEvery < 1, dbgEvery = 100; end
    bestWorst = -inf;                                            % best (largest) worst-margin seen so far
    tBab = tic; tPrev = 0;                                       % wall clock for node-throughput telemetry
    tProf = zeros(1,5);                                          % [pop bound pick cex push] cumulative seconds
    while M > 0
        tS = tic;
        info.rounds = info.rounds + 1;
        info.maxStack = max(info.maxStack, M);
        if M > maxStack
            status = 'unknown'; return;             % live set too large (memory guard)
        end
        B = min(maxFrontier, M);
        cols = (M - B + 1):M;                       % pop the top B nodes (LIFO -> DFS)
        fixc = cell(nOps, 1);
        % cast the popped batch to double (the type the bounding functions expect); only the big
        % fixStack stays int8 for memory -- fixc is just B columns, so the cast is cheap.
        for r = 1:numel(reluIdx), k = reluIdx(r); fixc{k} = double(fixStack{k}(:, cols)); end
        M = M - B;                                  % move pointer only; popped cols become free space
        info.nodes = info.nodes + B;
        if info.nodes > maxNodes
            status = 'unknown'; return;
        end
        if ~isempty(dbgD), wait(dbgD); end
        tProf(1) = tProf(1) + toc(tS); tS = tic;

        % bound the popped batch (reusing the tight root bounds, clamped per node, if rootTight)
        [margins, preL, preU, infeas, scoreC, bsf] = i_bound_batch(ops, reluIdx, x_lb, x_ub, C, precision, fixc, B, rootBounds, alphaIter, alphaLr, betaIter, alphaRoot, vmag, sharedSlopes);
        if ~bsf, info.soundFP32 = false; end   % M3b: downgrade if a batch used a non-sound-FP32 (alpha) path
        if ~isempty(dbgD), wait(dbgD); end
        tProf(2) = tProf(2) + toc(tS); tS = tic;
        % An INFEASIBLE node (a fixing combination that made the clamped IBP box empty,
        % preL>preU at some neuron) represents an EMPTY sub-region: the property holds
        % vacuously, so it is certified. Without this, IBP+CROWN cannot bound such a node,
        % so the BaB splits it forever and degrades a robust query to a false 'unknown'.
        undec = find(~(i_certify_dis(margins, gOff, rowGroups, margin) | infeas));
        % ---- TIER-2 per-node alpha+beta refinement (ADDITIVE; only the still-undecided subset) ----
        % The TIER-1 spec_dag screen (above) bounds all B nodes with the fixed root alpha + beta=0.
        % For the nodes it could NOT decide, optimize per-node [alpha;beta] split-duals via
        % gpu_bab_crown_alpha_dag (autodiff), warm-started from the amortized root alpha (11th arg) so
        % a few PGA iters refine instead of climbing from min-area. SOUND: each refined margin is a
        % valid lower bound (alpha in [0,1], beta>=0 weak Lagrangian duality on the split that
        % PARTITIONS the parent), and elementwise max(screen, refined) of two valid lower bounds is a
        % valid, tighter lower bound. The autodiff tape OOMs past ~betaFrontier nodes, so chunk it.
        % betaIter=0 -> this block is skipped entirely -> byte-identical to the prior screen.
        if betaIter > 0 && ~isempty(undec)
            refM = margins;
            nu0 = numel(undec);
            for cs = 1:betaFrontier:nu0
                sub = undec(cs : min(cs + betaFrontier - 1, nu0));
                subFix = cell(nOps, 1);
                for r = 1:numel(reluIdx), k = reluIdx(r); subFix{k} = fixc{k}(:, sub); end
                LBs = repmat(x_lb, 1, numel(sub)); UBs = repmat(x_ub, 1, numel(sub));
                try
                    refined = gpu_bab_crown_alpha_dag(ops, LBs, UBs, C, subFix, reluIdx, precision, ...
                                  max(alphaIter, betaIter), alphaLr, rootBounds, alphaRoot);
                    refined = gather(refined);
                    % SOUNDNESS guard (the -150 fence): a single-precision alpha+beta blowup can yield
                    % +Inf/NaN; max(screen, +Inf)=+Inf would propagate to i_certify_dis -> false 'robust'
                    % under TRUST_FP32 (no FP64 confirm). Force any non-finite refined to -Inf so the
                    % combine falls back to the FINITE, sound TIER-1 screen margin. (max(x,-Inf)=x;
                    % max(x,NaN)=x already, but NaN is made explicit too.)
                    refined(~isfinite(refined)) = -Inf;
                    % column correspondence guard: refined(:,i) MUST be the bound for node sub(i).
                    % alpha_dag's keep-best floors at min-area, and spec_dag-with-alphaRoot ==
                    % alpha_dag-warm-started bound-for-bound at beta=0, so refined >= screen-eps holds
                    % by construction; a violation flags a slicing/signature bug (fail to min-area).
                    refM(:, sub) = max(margins(:, sub), refined);
                catch
                    % any per-node refine failure -> keep the (sound) TIER-1 screen margin for these
                end
            end
            margins = refM;
            info.soundFP32 = false;                 % a beta batch has no derr -> not sound-FP32-emittable
            undec = find(~(i_certify_dis(margins, gOff, rowGroups, margin) | infeas));
        end
        % progress telemetry: stack-size trajectory is the convergence signal (shrinking => the
        % BaB is certifying faster than it splits; growing => bounds too loose, more nodes won't help)
        if dbgBab
            bw = min(min(margins, [], 1));           % worst (most-negative) margin in this batch
            if isfinite(bw), bestWorst = max(bestWorst, bw); end
            if mod(info.rounds, dbgEvery) == 0
                tNow = toc(tBab); dt = max(tNow - tPrev, 1e-6); tp = tProf / max(tNow,1e-6) * 100;
                fprintf('[bab] round=%d nodes=%d stack=%d certified=%d/%d worstMargin=%.4g bestWorst=%.4g | %.0f nodes/s (%.1fs) | pop%.0f bound%.0f pick%.0f cex%.0f push%.0f %%\n', ...
                    info.rounds, info.nodes, M, B - numel(undec), B, bw, bestWorst, ...
                    dbgEvery * B / dt, tNow, tp(1), tp(2), tp(3), tp(4), tp(5));
                tPrev = tNow;
            end
        end
        if isempty(undec)
            continue;                               % whole batch certified; pop the next
        end
        tS = tic;

        % periodic concrete counterexample search (cheap; argmax only -- halfspace sat is the dispatcher's job).
        % The box is fixed, so this only needs to run occasionally (the pre-loop check already covered it).
        if doCex && mod(info.rounds, 25) == 0
            [cex, lab] = i_find_cex(ops, x_lb, x_ub, trueLabel, nSample, precision);
            if ~isempty(cex)
                status = 'unsafe'; info.cex = cex; info.cexLabel = lab; return;
            end
        end
        if ~isempty(dbgD), wait(dbgD); end
        tProf(4) = tProf(4) + toc(tS); tS = tic;

        % ---- BINDING-SPEC BaBSR score (F0; bound-invariant, split-choice only) ----
        % TIER-1's scoreC sums |Aneg|*bu over ALL spec rows, so a neuron helping an already-avoided
        % spec can outrank the one helping the BLOCKING (least-avoided) disjunct -> a worse split,
        % a deeper tree. Recompute the score seeded with ONLY each node's binding row (argmin margin),
        % via the SAME spec_dag relaxation (nSpec_eff=1, ~1/nSpec cost). SOUND: this only changes
        % which neuron is split, never a returned margin. Off by default (byte-identical).
        scoreUse = scoreC;
        if bindingSpec && ~isempty(undec) && i_is_dag(ops)
            try
                [~, wIdx] = min(margins(:, undec), [], 1);     % binding (most-negative) row per undec node
                cSel = i_binding_C(C, wIdx, precision);        % 1 x nOut x numel(undec)
                subFix = cell(nOps, 1);
                for r = 1:numel(reluIdx), k = reluIdx(r); subFix{k} = fixc{k}(:, undec); end
                nu = numel(undec);
                LBs = repmat(x_lb, 1, nu); UBs = repmat(x_ub, 1, nu);
                [~, ~, ~, scB] = gpu_bab_crown_spec_dag(ops, LBs, UBs, C, precision, subFix, rootBounds, alphaRoot, {}, cSel);
                % scB{k} is dim_k x nu (undec columns); expand to full B width so i_pick_splits'
                % (:,undec) slice lines up (un-touched columns are never split -> their values unused).
                scoreUse = cell(nOps, 1);
                for r = 1:numel(reluIdx)
                    k = reluIdx(r);
                    if numel(scB) >= k && ~isempty(scB{k})
                        full = -inf(size(preL{k}, 1), B, precision);
                        full(:, undec) = gather(scB{k});
                        scoreUse{k} = full;
                    end
                end
            catch
                scoreUse = scoreC;                             % any failure -> fall back to TIER-1 score (sound)
            end
        end
        % split each undecided node on its highest BaBSR-score unstable unfixed neuron
        % (output-sensitivity x gap; falls back to largest-gap when no score is available)
        [sK, sJ, hasS] = i_pick_splits(reluIdx, preL, preU, fixc, undec, scoreUse);
        if ~isempty(dbgD), wait(dbgD); end
        tProf(3) = tProf(3) + toc(tS); tS = tic;
        if ~all(hasS)
            status = 'unknown'; return;             % an undecided node cannot be split
        end

        % push the two children of every undecided node onto the stack (write into free columns
        % above the pointer; grow capacity by doubling only when needed -> amortized O(B) per push)
        nu = numel(undec);
        need = M + 2 * nu;
        if need > maxStack
            status = 'unknown'; return;             % live set would exceed the memory guard
        end
        if need > cap
            newCap = cap; while newCap < need, newCap = 2 * newCap; end
            newCap = min(newCap, maxStack);
            for r = 1:numel(reluIdx)
                k = reluIdx(r);
                grown = zeros(reluDim(k), newCap, 'int8');
                grown(:, 1:M) = fixStack{k}(:, 1:M);
                fixStack{k} = grown;
            end
            cap = newCap;
        end
        for r = 1:numel(reluIdx)
            k = reluIdx(r);
            parent = fixc{k}(:, undec);             % dim_k x nu (int8)
            fixStack{k}(:, M+1     : M+nu)   = parent;     % active block
            fixStack{k}(:, M+nu+1  : M+2*nu) = parent;     % inactive block
        end
        for i = 1:nu
            k = sK(i); j = sJ(i);
            fixStack{k}(j, M + i)      =  int8(1);  % active child  (column M+i)
            fixStack{k}(j, M + nu + i) = -int8(1);  % inactive child (column M+nu+i)
        end
        M = M + 2 * nu;
        if ~isempty(dbgD), wait(dbgD); end
        tProf(5) = tProf(5) + toc(tS);
    end
    status = 'robust';
end

% ------------------------------------------------------------------------------------
function ok = i_certify_dis(margins, gOff, rowGroups, marginSlack)
% Disjunctive certification: a node is certified SAFE iff EVERY unsafe disjunct is avoided, and a
% disjunct {G*y<=g} is avoided iff SOME of its rows has a lower bound G_i*y-g_i > slack (the
% reachable set lies entirely outside that halfspace -> outside the polytope). margins: nRows x B
% (sound lower bound of G*y). Returns 1 x B. For argmax (each row its own disjunct, g=0) this is
% exactly all(margins>slack) -- the original argmax certification, bound-for-bound.
    av = (margins - gOff) > marginSlack;          % nRows x B : row i provably avoided
    ok = true(1, size(margins, 2));
    for d = 1:numel(rowGroups)
        ok = ok & any(av(rowGroups{d}, :), 1);    % disjunct d avoided iff some of its rows avoided
    end
end

% ------------------------------------------------------------------------------------
function [margins, preL, preU, infeasible, scoreCell, soundFP32] = i_bound_batch(ops, reluIdx, x_lb, x_ub, C, precision, fixc, B, rootBounds, alphaIter, alphaLr, betaIter, alphaRoot, vmag, sharedSlopes)
% Bound B frontier nodes (B <= maxFrontier) in one batched CROWN call. The backward CROWN
% (pagemtimes) runs on-device; margins and the per-relu pre-activation bounds are gathered to
% host (small) for the verdict + split-neuron selection. infeasible(j) is true when node j's
% fixings made the clamped box empty (preL>preU at some neuron) -- an empty sub-region the
% caller certifies vacuously. rootBounds (optional) routes the tight root bounds in (root-tight
% reuse). Node-bound tightening (FC nets only), strongest first:
%   betaIter>0  -> gpu_bab_crown_alpha_beta (JOINT alpha-CROWN + beta-CROWN split duals)
%   alphaIter>0 -> gpu_bab_crown_alpha_fix  (alpha-CROWN slopes only)
%   else        -> gpu_bab_crown_spec_dag   (fixed-slope root-tight CROWN)
% All sound (alpha in [0,1], beta>=0 are valid relaxations/Lagrangian duals).
    if nargin < 9, rootBounds = []; end
    if nargin < 10 || isempty(alphaIter), alphaIter = 0; end
    if nargin < 11 || isempty(alphaLr), alphaLr = 0.2; end
    if nargin < 12 || isempty(betaIter), betaIter = 0; end
    if nargin < 13, alphaRoot = {}; end
    if nargin < 14, vmag = {}; end                    % SOUND-FP32 (M3b): double vmag majorant (root)
    if nargin < 15, sharedSlopes = false; end
    LB = repmat(x_lb, 1, B); UB = repmat(x_ub, 1, B);
    % DAG nets (conv/normaffine/avgpool/add): with AMORTIZED root slopes (alphaRoot) bound the whole
    % frontier via spec_dag (fixed slopes, NO autodiff -> large frontier, the cifar memory fix);
    % else per-node alpha_dag (alpha+beta, autodiff -> small frontier) when alphaIter/betaIter>0;
    % else min-area spec_dag. FC-only alpha_fix/alpha_beta mis-bound conv/add (fail-open) -> never
    % used for DAG. All sound (alpha in [0,1], beta>=0).
    % sharedSlopes sends FC-only nets the same way (spec_dag and alpha_dag cover affine/relu too).
    isDAG = sharedSlopes || any(cellfun(@(o) any(strcmp(o.type, {'conv','normaffine','avgpool','add','concat','product'})), ops));
    sc = {}; sf = false;                              % per-relu BaBSR score (dim_k x B); sf = spec_dag was sound-FP32
    % SOUND-FP32 (M3b): the spec_dag branches thread `vmag` -> sound-widened margins + return their
    % soundFP32 flag. The alpha_dag/alpha_beta/alpha_fix branches have NO derr -> NOT sound-FP32 (sf
    % stays false) -> the caller will not emit from them.
    if isDAG
        if ~isempty(alphaRoot)
            [m, pL, pU, sc, sf] = gpu_bab_crown_spec_dag(ops, LB, UB, C, precision, fixc, rootBounds, alphaRoot, vmag);
        elseif alphaIter > 0 || betaIter > 0
            [m, ~, pL, pU] = gpu_bab_crown_alpha_dag(ops, LB, UB, C, fixc, reluIdx, precision, max(alphaIter,betaIter), alphaLr, rootBounds);
        else
            [m, pL, pU, sc, sf] = gpu_bab_crown_spec_dag(ops, LB, UB, C, precision, fixc, rootBounds, {}, vmag);
        end
    elseif betaIter > 0
        [m, ~, pL, pU] = gpu_bab_crown_alpha_beta(ops, LB, UB, C, fixc, reluIdx, precision, max(alphaIter,betaIter), alphaLr, rootBounds);
    elseif alphaIter > 0
        [m, ~, pL, pU] = gpu_bab_crown_alpha_fix(ops, LB, UB, C, fixc, reluIdx, precision, alphaIter, alphaLr, rootBounds);
    else
        [m, pL, pU, sc, sf] = gpu_bab_crown_spec_dag(ops, LB, UB, C, precision, fixc, rootBounds, {}, vmag);
    end
    soundFP32 = sf;
    margins = gather(m);
    preL = cell(numel(ops), 1); preU = cell(numel(ops), 1);
    scoreCell = cell(numel(ops), 1);
    infeasible = false(1, B);
    for r = 1:numel(reluIdx)
        k = reluIdx(r);
        preL{k} = gather(pL{k});
        preU{k} = gather(pU{k});
        if ~isempty(sc) && numel(sc) >= k && ~isempty(sc{k}), scoreCell{k} = gather(sc{k}); end
        infeasible = infeasible | any(preL{k} > preU{k} + 1e-6, 1);   % clamp made box empty
    end
end

% ------------------------------------------------------------------------------------
function [splitK, splitJ, hasSplit] = i_pick_splits(reluIdx, preL, preU, fixc, undec, scoreCell)
% For each undecided node, pick the unstable, unfixed neuron with the highest split score among
% all relu layers. When a per-relu BaBSR score is supplied (scoreCell{k} = sum_s |Aneg|*bu, the
% output-sensitivity-weighted intercept slack a split recovers), branch on the largest score --
% proper BaBSR, which closes the bound in far fewer nodes. Without a score (alpha_dag/FC paths),
% fall back to the largest ReLU relaxation gap bu = u*(-l)/(u-l) (BaBSR-lite). Returns the chosen
% relu op index + neuron index per node, and a flag (false => no splittable neuron left).
    if nargin < 6, scoreCell = {}; end
    nu = numel(undec);
    bestVal = -inf(1, nu);
    splitK  = zeros(1, nu);
    splitJ  = zeros(1, nu);
    for r = 1:numel(reluIdx)
        k = reluIdx(r);
        l = preL{k}(:, undec); u = preU{k}(:, undec);     % dim_k x nu
        uns = (l < 0) & (u > 0);
        if isempty(fixc{k}), free = true(size(l)); else, free = (fixc{k}(:, undec) == 0); end
        haveScore = ~isempty(scoreCell) && numel(scoreCell) >= k && ~isempty(scoreCell{k});
        if haveScore
            val = scoreCell{k}(:, undec);                  % BaBSR score (sensitivity x gap)
        else
            val = u .* (-l) ./ (u - l);                    % gap fallback
        end
        val(~(uns & free)) = -inf;
        [g, j] = max(val, [], 1);                          % 1 x nu
        better = g > bestVal;
        bestVal(better) = g(better);
        splitK(better)  = k;
        splitJ(better)  = j(better);
    end
    hasSplit = isfinite(bestVal);
end

% ------------------------------------------------------------------------------------
function [cex, lab] = i_find_cex(ops, LB, UB, trueLabel, nSample, precision)
% Exact forward eval at the box center + random in-box samples; return the first input that
% misclassifies (a genuine witness -> sound 'unsafe'). 'like' LB keeps the samples on the
% same device as the input (no host<->GPU transfer for the GPU path).
    cex = []; lab = [];
    X = (LB + UB) / 2;
    for s = 1:max(0, nSample)
        X = [X, LB + (UB - LB) .* rand(size(LB), 'like', LB)]; %#ok<AGROW>
    end
    Y = gpu_bab_ibp(ops, X, X, precision);
    [~, pred] = max(Y, [], 1);
    bad = find(pred ~= trueLabel, 1);
    if ~isempty(bad), cex = X(:, bad); lab = pred(bad); end
end

function v = i_get(s, f, d)
    if isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end

% ------------------------------------------------------------------------------------
function Cb = i_binding_C(C, wIdx, precision)
% Per-node binding-spec seed: 1 x nOut x B, where column b is the wIdx(b)-th row of C (the
% least-avoided / blocking disjunct's row for node b). Mirrors gpu_bab_crown_alpha_dag i_worst_C.
    nOut = size(C, 2); B = numel(wIdx);
    Cb = reshape(cast(C(wIdx, :), precision).', 1, nOut, B);
end

% ------------------------------------------------------------------------------------
function tf = i_is_dag(ops)
% spec_dag (and thus the binding-spec score path) supports DAG conv ops; FC-only nets route the
% non-DAG alpha/spec paths in i_bound_batch, so only enable the binding-spec score for DAG nets.
    tf = any(cellfun(@(o) any(strcmp(o.type, {'conv','normaffine','avgpool','add','concat','product','maxpool'})), ops));
end
