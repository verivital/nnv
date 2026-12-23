# Rotation, Blur, Light and Patches

A box around an image lets every pixel move on its own. Many changes of a real image
are larger than that but less free: a rotation by one degree moves all pixels
together, by one number. `ImagePerturbation` verifies a network for **every** value
of that number.

## Verify every angle

```matlab
addpath(fullfile(nnvroot, 'code', 'nnv', 'examples', 'NN', 'Perturbations'));
[nets, images, labels] = load_mnist_networks();       % two trained classifiers
img = images(:, :, 8);                                % a 7, height x width x channels
target = labels(8) + 1;                               % its label, counted from 1

p = ImagePerturbation.rotation(img, [-10 10]);
[result, info] = p.verify(nets.cnn, target);
disp(info.message)
```

```text
Robust: every perturbed image has label 8, for every value from -10 to 10 degrees
```

This is a proof for every angle between -10 and 10 degrees, not only for some of them.
`net` is an `NN` or any network that `matlab2nnv` converts.

## The perturbations

| Create with `ImagePerturbation.` | Parameter | Meaning |
|---|---|---|
| `rotation(img, [low high])` | degrees | turned about the center, counterclockwise |
| `translation(img, [low high], [rows columns])` | pixels | moved, by default to the right |
| `scaling(img, [low high])` | factor | enlarged about the center |
| `gaussianBlur(img, [low high])` | sigma | blurred evenly; 0 is no blur |
| `motionBlur(img, len, 'angle', a)` | strength | blurred along a line, as by a moving camera |
| `brightness(img, [low high])` | number added | lighter or darker |
| `contrast(img, [low high])` | factor | farther from the mean gray or nearer to it |
| `gamma(img, [low high])` | exponent | each pixel to that power |
| `haze(img, [low high], 'color', c)` | density | mixed with one color |
| `blend(img, target)` | strength | mixed with a second image of your own |
| `occlusion(img, [height width])` | position | a patch of any color, at every position |

`blend` covers every change whose full strength you can compute: rain, a shadow, a
watermark. Give it the changed image, and it verifies every strength from 0 to 1.

All of them take two more options:

- `'clip', [low high]` is the range of a pixel, `[0 1]` by default. A pixel that would
  leave it is set to its end. For pixels from 0 to 255 pass `'clip', [0 255]`.
- `'normalize', {mean, std}` is for a network that takes `(img - mean) ./ std`. The
  perturbation acts on the image, and the normalization follows.

`help ImagePerturbation.rotation` shows the options of one kind.

## Read the answer

| `result` | Meaning | See |
|---|---|---|
| 1 | robust for every value | |
| 0 | not robust | `info.parameter`, the value, and `info.image`, the counterexample |
| 2 | unknown | `info.open`, the parts without a proof; everything else is proved |

In place of a label, the second argument can be an array of `HalfSpace` objects, the
outputs that must not occur. To look at a perturbed image, use `imshow(p.apply(5))`.

## When the answer is unknown or slow

`verify` first runs some perturbed images through the network. Then it cuts the range
into pieces, and halves each piece that it cannot prove. Pass a struct as the third
argument to change that:

```matlab
options.maxPieces = 400;                                       % 100 by default
options.reachOptions = struct('reachMethod', 'approx-star');   % as in NN.reach
[result, info] = p.verify(net, target, options);
```

- An open part next to a value that breaks the property cannot be closed.
- A patch has one variable per pixel and channel. Small patches are quick, and
  `'stride', 3` checks every third position only.

## Use the sets

```matlab
S = p.set(0, 1);             % an ImageStar with every image from 0 to 1 degree
R = net.reach(S, struct('reachMethod', 'approx-star'));
```

The first predicate variable is the angle, from -1 at the low end to 1 at the high
end. The others are the errors of single pixels. `S = p.sets(8)` returns the sets of
eight equal parts. See {doc}`/theory/imagestar-volumestar` for how they are built.

## What the proof covers

The perturbed image is the one that the formulas give in real arithmetic, with
bilinear interpolation for the motions. An image library that uses another
interpolation or rounds the pixels to 8 bits computes a slightly different image, and
the proof does not speak about that one. As elsewhere in NNV, rounding errors of the
computation itself are not part of the sets.

## Run the examples

```matlab
cd code/nnv/examples/NN/Perturbations
verify_perturbations                  % ten perturbations, with pictures
T = benchmark_perturbations           % two networks, ten images
```

The Python version is `n2v.perturbations` in [n2v](https://github.com/sammsaski/n2v).
