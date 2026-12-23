function T = benchmark_perturbations(digits)
% T = benchmark_perturbations(digits)
% Two trained MNIST classifiers, one image per digit, ten perturbations each.
%
% @digits: which digits to use, 0:9 by default
% @T: one row per network and perturbation: how many images are robust, not
%     robust and unknown, the median and the longest time in seconds, and in wrong
%     the proofs that a grid of 500 values refutes, which must be 0

    if nargin < 1
        digits = 0:9;
    end
    kinds = {'rotation, 10 degrees', @(x) ImagePerturbation.rotation(x, [-10 10]); ...
        'translation, 2 pixels', @(x) ImagePerturbation.translation(x, [-2 2]); ...
        'scaling, 0.8 to 1.2', @(x) ImagePerturbation.scaling(x, [0.8 1.2]); ...
        'Gaussian blur, sigma 1.5', @(x) ImagePerturbation.gaussianBlur(x, [0 1.5]); ...
        'motion blur, 7 pixels', @(x) ImagePerturbation.motionBlur(x, 7, 'angle', 45); ...
        'brightness, 0.1', @(x) ImagePerturbation.brightness(x, [-0.1 0.1]); ...
        'contrast, 0.5 to 1.5', @(x) ImagePerturbation.contrast(x, [0.5 1.5]); ...
        'gamma, 0.5 to 2', @(x) ImagePerturbation.gamma(x, [0.5 2]); ...
        'haze, 0.2', @(x) ImagePerturbation.haze(x, [0 0.2]); ...
        'patch, 3 by 3', @(x) ImagePerturbation.occlusion(x, [3 3], 'stride', 3)};
    [nets, images, labels] = load_mnist_networks();
    names = fieldnames(nets);
    rows = {};
    fprintf('%-4s %-26s %7s %7s %8s %8s %8s %6s\n', 'net', 'perturbation', 'robust', 'not', 'unknown', 'median', 'longest', 'wrong');
    for n = 1:numel(names)
        net = nets.(names{n});
        for k = 1:size(kinds, 1)
            verdicts = [0 0 0];
            times = zeros(1, numel(digits));
            wrong = 0;
            for i = 1:numel(digits)
                p = kinds{k, 2}(images(:, :, digits(i) + 1));
                target = labels(digits(i) + 1) + 1;
                [result, info] = p.verify(net, target);
                verdicts(result + 1) = verdicts(result + 1) + 1;
                times(i) = info.time;
                wrong = wrong + (result == 1 && refuted(p, net, target));
            end
            row = {names{n}, kinds{k, 1}, verdicts(2), verdicts(1), verdicts(3), median(times), max(times), wrong};
            fprintf('%-4s %-26s %7d %7d %8d %8.1f %8.1f %6d\n', row{:});
            rows = [rows; row]; %#ok<AGROW>
        end
    end
    T = cell2table(rows, 'VariableNames', {'net', 'perturbation', 'robust', 'notRobust', 'unknown', 'medianTime', 'longestTime', 'wrong'});
end

function yes = refuted(p, net, target)
    % whether one of many perturbed images leaves the class
    yes = false;
    if isempty(p.Range)
        for i = 1:size(p.Positions, 1)
            for j = 1:5
                yes = yes || leaves(net, p.apply(p.Positions(i, :), rand(p.PatchSize)), target);
            end
        end
    else
        for t = linspace(p.Range(1), p.Range(2), 500)
            yes = yes || leaves(net, p.apply(t), target);
        end
    end
end

function yes = leaves(net, img, target)
    [~, class] = max(net.evaluate(img));
    yes = class ~= target;
end
