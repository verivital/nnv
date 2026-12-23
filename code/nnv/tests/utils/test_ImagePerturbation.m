% Tests for ImagePerturbation
% perturbation_reference.mat holds images and sets computed with n2v (Python).

data = load(fullfile(nnvroot, 'code', 'nnv', 'tests', 'utils', 'perturbation_reference.mat'));
x = data.x; y = data.y;

%% Test 1: Perturbed images and sets agree with n2v
norm = {'normalize', {[0.4 0.5], [0.2 0.3]}};
for k = 1:numel(data.cases)
    c = data.cases{k};
    p = makeCase(c.name, x, y, c.range, norm);
    for i = 1:numel(c.values)
        d = p.apply(c.values(i)) - c.images(:, :, :, i);
        assert(max(abs(d(:))) < 1e-9, ['image of ' c.name]);
    end
    S = p.set(c.part(1), c.part(2));
    assert(max(max(max(abs(S.V(:, :, :, 1) - c.center)))) < 1e-8, ['center of ' c.name]);
    assert(max(max(max(abs(S.V(:, :, :, 2) - c.slope)))) < 1e-8, ['slope of ' c.name]);
    assert(max(max(max(abs(sum(abs(S.V(:, :, :, 3:end)), 4) - c.error)))) < 1e-8, ['error of ' c.name]);
end

%% Test 2: Known images
z = zeros(5, 5); z(2, 4) = 1;
p = ImagePerturbation.rotation(z, [0 180]);
assert(isequal(p.apply(0), z));
a = p.apply(90); assert(abs(a(2, 2) - 1) < 1e-12);          % counterclockwise
p = ImagePerturbation.translation(z, [0 3]);
a = p.apply(1); assert(isequal(a, circshift(z, [0 1])));    % to the right
p = ImagePerturbation.translation(z, [0 3], [1 0]);
a = p.apply(2); assert(isequal(a, circshift(z, [2 0])));    % down
p = ImagePerturbation.gaussianBlur(z, [0 1], 'radius', 2);
assert(isequal(p.apply(0), z));
a = p.apply(1); assert(a(2, 4) < 0.3 && abs(a(1, 4) - a(3, 4)) > 0);
p = ImagePerturbation.haze(z, [0 1]);
assert(isequal(p.apply(1), ones(5, 5)));

%% Test 3: Cuts, and exact sets on a line
p = ImagePerturbation.haze(x, [0 0.5]);
assert(max(abs(p.cuts(2) - [0 0.25 0.5])) < 1e-15);
S = p.set(0, 0.25);
assert(S.numPred == 1, 'a mixture needs no error');
assert(max(max(max(abs(S.evaluate(-1) - x)))) < 1e-9);

%% Test 4: Images on another scale
p = ImagePerturbation.brightness(uint8(200 * ones(4, 4)), [0 100], 'clip', [0 255]);
assert(isequal(p.apply(100), 255 * ones(4, 4)));
p = ImagePerturbation.brightness(200 * ones(4, 4), [0 100], 'clip', []);
assert(isequal(p.apply(100), 300 * ones(4, 4)));

%% Test 5: Robust, not robust and unknown
net = marginNetwork(0.9);                 % class 1 while the mean pixel is below 0.9
img = 0.5 * ones(4, 4);
[r, info] = ImagePerturbation.brightness(img, [0 0.3]).verify(net, 1);
assert(r == 1 && isempty(info.open) && info.numSets == 4);
[r, info] = ImagePerturbation.brightness(img, [0 0.45]).verify(net, 1);
assert(r == 0 && info.parameter > 0.4 - 1e-9);
[~, class] = max(net.evaluate(info.image)); assert(class == 2);
[r, info] = ImagePerturbation.brightness(img, [0 0.45]).verify(net, 1, struct('samples', 0, 'maxPieces', 30));
assert(r == 2 && size(info.open, 1) == 1);
assert(info.open(1) > 0.3 && info.open(1) <= 0.4 && abs(info.open(2) - 0.45) < 1e-12);

%% Test 6: Unsafe outputs in place of a label
net = marginNetwork(0.9); img = 0.5 * ones(4, 4);
p = ImagePerturbation.brightness(img, [0 0.3]);
assert(p.verify(net, HalfSpace([0 -1], -1)) == 1);          % y2 >= 1 never occurs
assert(p.verify(net, HalfSpace([0 -1], 0.5)) == 0);         % y2 >= -0.5 does
both = [HalfSpace([0 -1], -1); HalfSpace([0 -1], 0.5)];      % one of them is enough
assert(p.verify(net, both) == 0);

%% Test 7: A patch at every position
net = marginNetwork(0.6); img = 0.5 * ones(4, 4);
p = ImagePerturbation.occlusion(img, [1 1]);
assert(size(p.Positions, 1) == 16);
[r, info] = p.verify(net, 1);
assert(r == 1 && info.numSets == 16);
p = ImagePerturbation.occlusion(img, [2 2]);                 % mean up to 0.625
[r, info] = p.verify(net, 1);
assert(r == 0 && numel(info.parameter) == 2);
[r, info] = p.verify(net, 1, struct('samples', 0));
assert(r == 2 && size(info.open, 1) == 9);
p = ImagePerturbation.occlusion(zeros(6, 9), [3 2], 'stride', 3);
assert(isequal(unique(p.Positions(:, 1))', [1 4]) && isequal(unique(p.Positions(:, 2))', [1 4 7 8]));
S = p.set(1); assert(S.numPred == 6);

%% Test 8: Mistakes are named
img = 0.5 * ones(4, 4);
fails(@() ImagePerturbation.rotation(200 * img, [0 1]), 'clip');
fails(@() ImagePerturbation.rotation(img, [1 0]), 'range');
fails(@() ImagePerturbation.rotation(img, [0 1], 'filling', 1), 'filling');
fails(@() ImagePerturbation.gaussianBlur(img, [0 5]), 'radius');
fails(@() ImagePerturbation.scaling(img, [0 1]), 'positive');
fails(@() ImagePerturbation.gamma(img, [0 1]), 'positive');
fails(@() ImagePerturbation.blend(img, ones(3, 3)), 'size');
fails(@() ImagePerturbation.occlusion(img, [5 1]), 'patch');
fails(@() ImagePerturbation.haze(img, [0 1]).verify(marginNetwork(1), 3), 'target');
fails(@() ImagePerturbation.brightness(img, [0.5, 0.5 + eps(0.5)]), 'narrower than');
fails(@() ImagePerturbation.scaling(img, [1e-320 2e-320]), 'narrower than');
fails(@() ImagePerturbation.scaling(img, [1e-5 1]), 'at least 0.01');
fails(@() ImagePerturbation.rotation(img, [1e300 1.1e300]), 'beyond');
fails(@() ImagePerturbation.rotation(img, [0 2e-9]).sets(1e6), 'too many');
fails(@() ImagePerturbation.occlusion(img, [1 1], 'values', [0 2]), 'clip');
fails(@() ImagePerturbation.occlusion(img, [1 1], 'values', -0.1), 'clip');
p = ImagePerturbation.occlusion(img, [1 1], 'values', [0 2], 'clip', []);
assert(isequal(p.PatchValues, [0 2]));

%% Test 9: The narrowest range still gives a set that holds the images
img = reshape(linspace(0.1, 0.9, 42), 6, 7);
narrow = {ImagePerturbation.rotation(img, [0 2e-9]), ImagePerturbation.scaling(img, [1, 1 + 2e-9]), ...
    ImagePerturbation.brightness(img, [0.1, 0.1 + 2e-9]), ImagePerturbation.gamma(img, [1, 1 + 2e-9])};
for i = 1:numel(narrow)
    p = narrow{i};
    S = p.set(p.Range(1), p.Range(2));
    radius = sum(abs(S.V(:, :, :, 2:end)), 4);
    for t = linspace(p.Range(1), p.Range(2), 5)
        assert(all(all(abs(p.apply(t) - S.V(:, :, :, 1)) <= radius + 1e-14)), p.Name);
    end
end

%% Test 10: A piece is not halved until it is empty
% At brightness 0.3 the two scores are equal, so the piece around it has no proof
p = ImagePerturbation.brightness(zeros(4, 4), [0 1]);
[result, info] = p.verify(marginNetwork(0.3), HalfSpace([1 -1; -1 1], [0; 0]), ...
    struct('samples', 0, 'maxPieces', 1000));
assert(result == 2 && info.numSets < 200, info.message);
assert(size(info.open, 1) == 1 && info.open(1) <= 0.3 + 1e-9 && info.open(2) >= 0.3 - 1e-9 && diff(info.open) < 1e-7);

%% Test 11: Only parts of the range have a set
p = ImagePerturbation.scaling(0.5 * ones(4, 4), [0.8 1.2]);
fails(@() p.set(0.5, 0.9), 'within');
fails(@() p.set(0.9, 1.3), 'within');
fails(@() p.set(1.1, 0.9), 'within');
fails(@() p.set(1, 1), 'within');
fails(@() p.set(1), 'within');
fails(@() p.set(1, 1 + 4 * eps), 'narrow');
fails(@() p.set(NaN, 1), 'within');
S = p.set(0.8, 1.2); assert(all(isfinite(S.V(:))));
p = ImagePerturbation.occlusion(0.5 * ones(4, 4), [2 2]);
fails(@() p.set(10), 'position');
fails(@() p.set(0), 'position');
fails(@() p.apply([4 4], 1), 'position');

%% Test 12: A small deviation does not hide the error of a pixel
% Every image lies in its set, measured in the units of the network
img = reshape([0 1e-12 1e-9 0.3 0.7 1], 2, 3);
small = {'normalize', {0, 1e-12}};
kinds = {ImagePerturbation.gamma(1e-12, [0.9 1.1], small{:}), ImagePerturbation.gamma(img, [0.9 1.1], small{:}), ...
    ImagePerturbation.rotation(img * 1e-10, [-5 5], small{:}), ImagePerturbation.gaussianBlur(img * 1e-10, [0 0.4], 'radius', 1, small{:}), ...
    ImagePerturbation.brightness(img * 1e-10, [-1e-8 1e-8], small{:}), ImagePerturbation.contrast(img * 1e-10, [0.5 1.5], small{:})};
for i = 1:numel(kinds)
    p = kinds{i};
    S = p.set(p.Range(1), mean(p.Range));
    radius = sum(abs(S.V(:, :, :, 2:end)), 4);
    for t = linspace(p.Range(1), mean(p.Range), 21)
        miss = abs(p.apply(t) - S.V(:, :, :, 1)) - radius;
        assert(max(miss(:)) <= 1e-13 * max(abs(S.V(:))), p.Name);
    end
end
[r, info] = kinds{1}.verify(identityNetwork(), HalfSpace(-1, -15), struct('samples', 0));
assert(r == 2, info.message);                                % the image at 0.9 is above 15

%% Test 13: Equal scores at one value are no proof
W = ones(1, 16) / 16;
net = NN({FlattenLayer('flatten', 1, 1, {'in'}, {'out'}), FullyConnectedLayer([W; -W], [-.7001; .7001]), ...
    ReluLayer, FullyConnectedLayer([1 1; 0 0], [0; 0])});
net.Layers{1}.Type = 'nnet.cnn.layer.FlattenLayer'; net.OutputSize = 2;
[r, info] = ImagePerturbation.brightness(.5 * ones(4, 4), [0 .45]).verify(net, HalfSpace([1 -1], 0));
assert(r ~= 1, info.message);

function p = makeCase(name, x, y, r, norm)
    switch name
        case 'rotation', p = ImagePerturbation.rotation(x, r, 'fill', 0.25, norm{:});
        case 'translation', p = ImagePerturbation.translation(x, r, [1 -0.5]);
        case 'scaling', p = ImagePerturbation.scaling(x, r, 'fill', 0.5);
        case 'gaussianBlur', p = ImagePerturbation.gaussianBlur(x, r, 'radius', 3);
        case 'motionBlur', p = ImagePerturbation.motionBlur(x, 4, 'angle', 30, 'strength', r);
        case 'brightness', p = ImagePerturbation.brightness(x, r);
        case 'contrast', p = ImagePerturbation.contrast(x, r, norm{:});
        case 'gamma', p = ImagePerturbation.gamma(x, r);
        case 'haze', p = ImagePerturbation.haze(x, r, 'color', [0.8 0.6]);
        case 'blend', p = ImagePerturbation.blend(x, y, r);
    end
end

function net = marginNetwork(limit)
    % y1 - y2 = limit - mean(x), for a 4 x 4 image
    W = [-ones(1, 16) / 16; ones(1, 16) / 16] / 2;
    net = NN({FlattenLayer('flatten', 1, 1, {'in'}, {'out'}), FullyConnectedLayer(W, [limit; -limit] / 2)});
    net.Layers{1}.Type = 'nnet.cnn.layer.FlattenLayer';
    net.OutputSize = 2;
end

function net = identityNetwork()
    % the pixel itself, for an image of one pixel
    net = NN({FlattenLayer('flatten', 1, 1, {'in'}, {'out'}), FullyConnectedLayer(1, 0)});
    net.Layers{1}.Type = 'nnet.cnn.layer.FlattenLayer';
    net.OutputSize = 1;
end

function fails(f, word)
    message = '';
    try
        f();
    catch err
        message = err.message;
    end
    assert(~isempty(strfind(message, word)), ['expected an error about ' word ', got: ' message]); %#ok<STREMP>
end
