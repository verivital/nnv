# Rotation, blur, light and patches

`ImagePerturbation` verifies a network for every angle of a rotation, every strength
of a blur or every position of a patch. See the
[guide](https://verivital.github.io/nnv/examples/image-perturbations.html).

| File | Content |
|---|---|
| `verify_perturbations.m` | Ten perturbations of one image, with counterexamples |
| `benchmark_perturbations.m` | Two networks, ten images, ten perturbations, with every proof checked on a grid |
| `load_mnist_networks.m` | Two small trained MNIST classifiers and one test image per digit |

```matlab
verify_perturbations
T = benchmark_perturbations       % or benchmark_perturbations(7) for one digit
```

The networks and images are those of the
[n2v](https://github.com/sammsaski/n2v) tutorial.
