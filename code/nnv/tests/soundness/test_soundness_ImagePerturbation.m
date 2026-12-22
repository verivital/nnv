% Soundness tests for ImagePerturbation
% Every perturbed image must lie in the set of its part of the range, and a proof
% must agree with the network on a fine grid.

rng(11);

%% Test 1: Sets hold every perturbed image
kinds = {'rotation', 'translation', 'scaling', 'gaussianBlur', 'motionBlur', 'brightness', 'contrast', 'gamma', 'haze', 'blend'};
for k = 1:numel(kinds)
    for trial = 1:4
        x = rand(randi([4 9]), randi([4 9]), randi(3));
        if mod(trial, 2) == 0, x = round(x); end             % black and white, at the ends of the range
        p = randomPerturbation(kinds{k}, x);
        cuts = p.cuts(randi(4));
        for i = 1:numel(cuts) - 1
            S = p.set(cuts(i), cuts(i + 1));
            room = sum(abs(S.V(:, :, :, 3:end)), 4) + 1e-9;
            for s = linspace(-1, 1, 41)
                t = cuts(i) + (cuts(i + 1) - cuts(i)) * (s + 1) / 2;
                gap = abs(p.apply(t) - S.V(:, :, :, 1) - s * S.V(:, :, :, 2)) - room;
                assert(max(gap(:)) <= 0, [kinds{k} ': an image is outside its set']);
            end
        end
    end
end

%% Test 2: Shorter pieces leave smaller errors
x = rand(8, 8);
last = inf;
for width = [8 4 2 1]
    p = ImagePerturbation.rotation(x, [0 width]);
    S = p.set(0, width);
    e = max(max(sum(abs(S.V(:, :, 1, 3:end)), 4)));
    assert(e < last); last = e;
end

%% Test 3: Proofs agree with sampling
verdicts = zeros(1, 3);
for trial = 1:20
    x = rand(5, 5);
    net = NN({FlattenLayer('flatten', 1, 1, {'in'}, {'out'}), FullyConnectedLayer(randn(6, 25), randn(6, 1)), ReluLayer, ...
        FullyConnectedLayer(randn(3, 6), randn(3, 1))});
    net.Layers{1}.Type = 'nnet.cnn.layer.FlattenLayer';
    net.OutputSize = 3;
    names = {'rotation', 'brightness', 'gamma', 'gaussianBlur'};
    p = randomPerturbation(names{1 + mod(trial, 4)}, x);
    [~, class] = max(net.evaluate(p.apply(p.Range(1))));
    [result, info] = p.verify(net, class, struct('samples', 5 * mod(trial, 2), 'maxPieces', 20));
    verdicts(result + 1) = verdicts(result + 1) + 1;
    same = true;
    for t = linspace(p.Range(1), p.Range(2), 200)
        [~, c] = max(net.evaluate(p.apply(t)));
        same = same && c == class;
    end
    assert(result ~= 1 || same, 'a false proof');
    if result == 0
        [~, c] = max(net.evaluate(info.image));
        assert(c ~= class, 'the counterexample is none');
    end
end
assert(verdicts(2) >= 5, 'too few proofs to say anything');

function p = randomPerturbation(kind, x)
    a = rand; b = a + 0.05 + rand;
    switch kind
        case 'rotation', p = ImagePerturbation.rotation(x, [100 * a, 100 * a + 20 * b], 'fill', rand);
        case 'translation', p = ImagePerturbation.translation(x, [-2 * a, 2 * b], randn(1, 2));
        case 'scaling', p = ImagePerturbation.scaling(x, [0.4 + a / 2, 0.4 + b], 'fill', rand);
        case 'gaussianBlur', p = ImagePerturbation.gaussianBlur(x, [a * (rand > 0.5), b], 'radius', 3);
        case 'motionBlur', p = ImagePerturbation.motionBlur(x, randi(6), 'angle', 360 * rand);
        case 'brightness', p = ImagePerturbation.brightness(x, [-a, b]);
        case 'contrast', p = ImagePerturbation.contrast(x, [a, 2 * b]);
        case 'gamma', p = ImagePerturbation.gamma(x, [0.05 + a, 0.05 + 2 * b]);
        case 'haze', p = ImagePerturbation.haze(x, [a / 2, min(b, 1)], 'normalize', {0.4, 0.2});
        case 'blend', p = ImagePerturbation.blend(x, rand(size(x)), [-a, b]);
    end
end
