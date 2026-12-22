function tests = test_matlab2nnv_format_layers
%TEST_MATLAB2NNV_FORMAT_LAYERS  ONNX Flatten/Reshape as imported by R2026b.
%
%   R2026b imports an ONNX Flatten or Reshape as a chain of built-in layers
%   (Format -> [Permute] -> Reshape... -> Format) instead of one layer. The
%   permute layer sets the element order, so the chain must become the matching
%   NNV flatten, and a chain that is not understood must be refused.
%
%   The tests with ONNX files need R2026a or later. The tests that build the
%   chains by hand need formatLayer (R2026b) and are skipped in older releases.
%
%   To run: results = runtests('test_matlab2nnv_format_layers')
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    w = warning('off', 'all');
    tc.addTeardown(@() warning(w));
    import matlab.unittest.fixtures.TemporaryFolderFixture
    import matlab.unittest.fixtures.CurrentFolderFixture
    d = tc.applyFixture(TemporaryFolderFixture);
    tc.applyFixture(CurrentFolderFixture(d.Folder));   % the importer writes +packages to pwd
end

% ---------- ONNX files with outputs from onnxruntime ----------

function test_onnx_conv_flatten_fc(tc)
    % (1,2,7,5) image -> Conv -> Relu -> Flatten -> Gemm
    [net, nn] = check_onnx(tc, 'conv_flatten_fc', 'BCSS');
    verify_reach_contains(tc, nn, net.Layers(1).InputSize);
    verify_gpu_bab_ops(tc, nn, net.Layers(1).InputSize);
end

function test_onnx_conv_reshape_fc(tc)
    % the same network with Reshape [1 -1], as in metaroom
    [net, nn] = check_onnx(tc, 'conv_reshape_fc', 'BCSS');
    verify_reach_contains(tc, nn, net.Layers(1).InputSize);
end

% ---------- hand-built chains (R2026b and later) ----------

function test_flatten_with_batch_kept(tc)
    % ONNX Flatten: the batch dimension is not part of the reshape
    net = chain_net(tc, {[]}, 'OperationDimension', 1:3);
    nn = matlab2nnv(net);
    verifyEqual(tc, sum(cellfun(@(l) isa(l, 'FlattenLayer'), nn.Layers)), 1);
    verify_faithful(tc, net, nn, [4 3 2]);
    verify_reach_contains(tc, nn, [4 3 2]);
end

function test_flatten_with_batch_fixed_to_one(tc)
    % ONNX Reshape to [1 -1]
    net = chain_net(tc, {[], 1});
    nn = matlab2nnv(net);
    verify_faithful(tc, net, nn, [4 3 2]);
    verify_reach_contains(tc, nn, [4 3 2]);
end

function test_flatten_with_fixed_length(tc)
    % ONNX Reshape to [-1 24] on 24 elements
    net = chain_net(tc, {24, []});
    nn = matlab2nnv(net);
    verify_faithful(tc, net, nn, [4 3 2]);
    verify_reach_contains(tc, nn, [4 3 2]);
end

function test_reshape_to_image_and_back_is_identity(tc)
    assume_format_layer(tc);
    net = dlnetwork([
        featureInputLayer(24, 'Name', 'in')
        formatLayer('UU', 'Name', 'f1')
        reshapeLayer(4, 3, 2, [], 'Name', 'r1')
        reshapeLayer(24, [], 'Name', 'r2')
        formatLayer('CB', 'Name', 'f2')
        fullyConnectedLayer(3, 'Name', 'fc')]);
    nn = matlab2nnv(net);
    verifyFalse(tc, any(cellfun(@(l) isa(l, 'FlattenLayer'), nn.Layers)));
    verify_faithful(tc, net, nn, 24);
    verify_gpu_bab_ops(tc, nn, [24 1]);
end

function test_unknown_permutation_is_refused(tc)
    assume_format_layer(tc);
    net = image_chain([formatLayer('UUUU', 'Name', 'f1'); permuteLayer([3 1 2 4], 'Name', 'p')
        reshapeLayer([], 'OperationDimension', 1:3, 'Name', 'r'); formatLayer('CB', 'Name', 'f2')]);
    verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
end

function test_image_without_or_with_two_permutations_is_refused(tc)
    assume_format_layer(tc);
    p = permuteLayer([2 1 3 4], 'Name', 'p');
    q = permuteLayer([2 1 3 4], 'Name', 'q');
    for perms = {[], [p; q]}
        net = image_chain([formatLayer('UUUU', 'Name', 'f1'); perms{1}
            reshapeLayer([], 'OperationDimension', 1:3, 'Name', 'r'); formatLayer('CB', 'Name', 'f2')]);
        verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
    end
end

function test_transposing_format_is_refused(tc)
    % 'BC' on unlabelled data moves the first dimension to the batch
    assume_format_layer(tc);
    net = dlnetwork([
        featureInputLayer(6, 'Name', 'in')
        formatLayer('UU', 'Name', 'f1')
        formatLayer('BC', 'Name', 'f2')
        fullyConnectedLayer(3, 'Name', 'fc')], 'Initialize', false);
    verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
end

function test_reshape_that_splits_the_batch_is_refused(tc)
    % [-1 12] on 24 elements makes a batch of two
    assume_format_layer(tc);
    net = dlnetwork([
        imageInputLayer([4 3 2], 'Normalization', 'none', 'Name', 'in')
        formatLayer('UUUU', 'Name', 'f1')
        permuteLayer([2 1 3 4], 'Name', 'p')
        reshapeLayer(12, [], 'Name', 'r')
        formatLayer('CB', 'Name', 'f2')
        reluLayer('Name', 'relu')]);
    verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
    % a fully connected layer with 12 inputs accepts both samples
    net = chain_net(tc, {12, []});
    verifyEqual(tc, net.Layers(end).InputSize, 12);
    verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
end

function test_fixed_length_without_an_initialized_network_is_refused(tc)
    % the number of elements that reach the chain is not known
    assume_format_layer(tc);
    net = image_chain([formatLayer('UUUU', 'Name', 'f1'); permuteLayer([2 1 3 4], 'Name', 'p')
        reshapeLayer(24, [], 'Name', 'r'); formatLayer('CB', 'Name', 'f2')], false);
    verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
end

function test_branch_inside_the_chain_is_refused(tc)
    % the second branch would read the data before the permute layer
    assume_format_layer(tc);
    net = image_chain([formatLayer('UUUU', 'Name', 'f1'); permuteLayer([2 1 3 4], 'Name', 'p')
        reshapeLayer([], 'OperationDimension', 1:3, 'Name', 'r'); formatLayer('CB', 'Name', 'f2')], false);
    net = addLayers(net, [reshapeLayer([], 'OperationDimension', 1:3, 'Name', 'rb')
        formatLayer('CB', 'Name', 'fb'); fullyConnectedLayer(3, 'Name', 'fcb')]);
    net = connectLayers(net, 'f1', 'rb');
    verifyError(tc, @() matlab2nnv(net), 'matlab2nnv:unsupportedReshapeChain');
end

% ---------- helpers ----------

function assume_format_layer(tc)
    assumeTrue(tc, ~isempty(which('formatLayer')), 'formatLayer needs R2026b');
end

function net = chain_net(tc, sz, varargin)
    assume_format_layer(tc);
    net = image_chain([formatLayer('UUUU', 'Name', 'f1'); permuteLayer([2 1 3 4], 'Name', 'p')
        reshapeLayer(sz{:}, 'Name', 'r', varargin{:}); formatLayer('CB', 'Name', 'f2')]);
end

function net = image_chain(chain, init)
    if nargin < 2, init = true; end
    rng(1);
    net = dlnetwork([imageInputLayer([4 3 2], 'Normalization', 'none', 'Name', 'in'); chain
        fullyConnectedLayer(3, 'Name', 'fc')], 'Initialize', init);
end

function [net, nn] = check_onnx(tc, name, fmt)
    % older importers make custom layers of these files, which matlab2nnv does not support
    assumeFalse(tc, isMATLABReleaseOlderThan("R2026a"), 'needs R2026a or later');
    d = fullfile(fileparts(mfilename('fullpath')), 'onnx_flatten');
    ref = jsondecode(fileread(fullfile(d, [name '.json'])));   % row-major input and output
    try
        net = importNetworkFromONNX(fullfile(d, [name '.onnx']), 'InputDataFormats', fmt, 'OutputDataFormats', 'BC');
    catch e
        assumeFail(tc, ['ONNX import not available: ' e.message]);
    end
    nn = matlab2nnv(net);
    s = ref.shape(:)';                                         % N C H W
    x = permute(reshape(ref.x, s([4 3 2])), [2 1 3]);          % -> H W C
    got = double(nn.evaluate(x));
    verifyEqual(tc, got(:), ref.y(:), 'AbsTol', 1e-4);
end

function verify_faithful(tc, net, nn, sz)
    rng(2);
    for k = 1:5
        if isscalar(sz), x = randn(sz, 1); f = 'CB'; else, x = randn(sz); f = 'SSCB'; end
        want = double(extractdata(predict(net, dlarray(single(x), f))));
        got = double(nn.evaluate(x));
        verifyEqual(tc, got(:), want(:), 'AbsTol', 1e-4 * max(1, max(abs(want(:)))));
    end
end

function verify_reach_contains(tc, nn, sz)
    rng(3);
    c = randn(sz); e = 0.05;
    opt = struct('reachMethod', 'approx-star');
    [lb, ub] = nn.reach(ImageStar(c - e, c + e), opt).getRanges();
    for k = 1:20
        y = double(nn.evaluate(c + e * (2 * rand(sz) - 1)));
        verifyGreaterThanOrEqual(tc, y(:), lb(:) - 1e-5);
        verifyLessThanOrEqual(tc, y(:), ub(:) + 1e-5);
    end
end

function verify_gpu_bab_ops(tc, nn, sz)
    % the branch-and-bound pre-checks need an op list that equals the network
    rng(4);
    x = randn(sz);
    y = double(nn.evaluate(x));
    found = false;
    for order = ["colmajor", "chw_rowmajor", "hwc_rowmajor"]
        z = gpu_bab_ibp(nn_to_ops(nn, char(order), numel(x)), x(:), x(:), 'double');
        found = found || max(abs(z(:) - y(:))) < 1e-4 * max(1, max(abs(y(:))));
    end
    verifyTrue(tc, found);
end
