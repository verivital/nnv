function [nets, images, labels] = load_mnist_networks()
% [nets, images, labels] = load_mnist_networks()
% Two small trained MNIST classifiers and one test image per digit.
%
% @nets: struct with the NNs fc (two hidden layers of 30 ReLUs) and cnn (two
%        blocks of convolution, ReLU and average pooling, then a linear layer)
% @images: 28 x 28 x 10, pixels in [0, 1]
% @labels: 1 x 10, the digits. Digit d is output d + 1

    data = load(fullfile(fileparts(mfilename('fullpath')), 'mnist_networks.mat'));
    images = double(data.images) / 255;
    labels = data.labels;

    w = data.fc;
    fc = NN({flatten(), dense(w.W1, w.b1), ReluLayer(), dense(w.W2, w.b2), ReluLayer(), dense(w.W3, w.b3)});
    w = data.cnn;
    cnn = NN({Conv2DLayer(double(w.W1), double(w.b1), [1 1 1 1], [1 1], [1 1]), ReluLayer(), AveragePooling2DLayer([2 2], [2 2], [0 0 0 0]), ...
        Conv2DLayer(double(w.W2), double(w.b2), [1 1 1 1], [1 1], [1 1]), ReluLayer(), AveragePooling2DLayer([2 2], [2 2], [0 0 0 0]), ...
        flatten(), dense(w.W3, w.b3)});
    fc.OutputSize = 10;
    cnn.OutputSize = 10;
    nets = struct('fc', fc, 'cnn', cnn);
end

function L = flatten()
    L = FlattenLayer('flatten', 1, 1, {'in'}, {'out'});
    L.Type = 'nnet.cnn.layer.FlattenLayer';
end

function L = dense(W, b)
    L = FullyConnectedLayer(double(W), double(b(:)));
end
