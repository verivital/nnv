%% Verify an MNIST classifier under rotation, blur, a change of light and a patch
% A box around an image lets every pixel move on its own. ImagePerturbation moves
% all pixels together, with one number such as an angle, and proves or refutes a
% property for every value of it. Run startup_nnv first.

%% 1. A network and an image
[nets, images, labels] = load_mnist_networks();
net = nets.cnn;
k = 8;                              % the 7
img = images(:, :, k);              % height x width x channels
target = labels(k) + 1;             % labels count from 1

%% 2. One question
% Is every image between -10 and 10 degrees still a 7?
p = ImagePerturbation.rotation(img, [-10 10]);
[result, info] = p.verify(net, target);         % 1 robust, 0 not robust, 2 unknown
disp(info.message)

%% 3. The other perturbations
cases = {ImagePerturbation.translation(img, [-2 2]), ...
    ImagePerturbation.scaling(img, [0.8 1.2]), ...
    ImagePerturbation.gaussianBlur(img, [0 1.5]), ...
    ImagePerturbation.motionBlur(img, 7, 'angle', 45), ...
    ImagePerturbation.brightness(img, [-0.1 0.1]), ...
    ImagePerturbation.contrast(img, [0.5 1.5]), ...
    ImagePerturbation.gamma(img, [0.5 2]), ...
    ImagePerturbation.haze(img, [0 0.5]), ...
    ImagePerturbation.occlusion(img, [3 3], 'stride', 3)};
for i = 1:numel(cases)
    [~, info] = cases{i}.verify(net, target);
    fprintf('%-13s %s (%.1f s)\n', cases{i}.Name, info.message, info.time);
    if ~isempty(info.image)
        broken = info.image;        % a counterexample
    end
end

%% 4. Look at the images
figure;
views = {p.apply(-10), p.apply(10), broken};
names = {'-10 degrees', '10 degrees', 'last counterexample'};
for i = 1:3
    subplot(1, 3, i);
    imagesc(views{i}, [0 1]); axis image off; title(names{i});
end
colormap gray

%% 5. The sets themselves
% For your own reachability options: the ImageStar of the angles from 0 to 1 degree
S = p.set(0, 1);
R = net.reach(S, struct('reachMethod', 'approx-star'));
[lb, ub] = R.getRanges();
disp([lb(:), ub(:)])
