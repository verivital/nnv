# Kolmogorov-Arnold Networks

A Kolmogorov-Arnold network (KAN) has a learned univariate function, a B-spline
plus an optional SiLU term, on every edge, and a plain sum at every node. In NNV a
KAN is an `NN` made of `KANLayer` objects.

## Load a network

```matlab
net = load_KAN_from_mat('net.mat');
```

Efficient-kan and pykan models are exported from Python with n2v:

```python
from n2v.utils import convert_kan, save_kan
save_kan(convert_kan(model), "net.mat")
```

Or build the layers from their parameters. `KANLayer` mixes with other layers.

```matlab
% coefs: outputs x inputs x (G + k),  grid: inputs x (G + 2k + 1) knots,
% base:  outputs x inputs weights of the SiLU branch, or [] for none
net = NN({KANLayer(coefs, grid, 3, base), ReluLayer(), FullyConnectedLayer(W, b)});
```

The spline is zero outside its extended grid. NNV models that exactly, so inputs
that leave the grid are handled soundly.

## Reachable sets and verification

```matlab
X = Star(x - 0.05, x + 0.05);
R = net.reach(X, struct('reachMethod', 'approx-star'));
res = net.verify_robustness(X, struct('reachMethod', 'exact-star'), target);
```

| `reachMethod` | Order 1, no SiLU branch | Other KANs |
|---|---|---|
| `exact-star` | exact, splits at the spline knots | sound, splits at the knots and relaxes |
| `approx-star` | sound, one star | sound, one star |
| `relax-star`, `abs-dom` | sound, no LPs in KAN layers | sound, no LPs in KAN layers |
| `approx-zono` | sound | sound |

For a KAN that is not piecewise affine, `exact-star` gives an over-approximation.
NNV then warns, and answers *unknown* instead of *not robust*.

Three layer properties control the star methods:

- `SplitKnots`: `true` splits at the knots also for `approx-star`.
- `MaxStars`: the most stars one input star may become per layer.
- `Tighten`: bound each relaxed edge by its own range, at the price of one variable
  per edge. By default this depends on the layer's size.

The number of stars depends on a layer's input width and grid, not on its output
width, because all edges that leave an input have their knots at the same places.

## Run the examples

```matlab
cd code/nnv/examples/NN/KAN
verify_KAN
T = benchmark_KAN(6)
```

`benchmark_KAN` compares every verdict with that of an independent implementation.

NNV covers the star and zonotope methods. Bound propagation (CROWN) and the exact
MILP for KANs are available in n2v.

See {doc}`/theory/kan-cbf` for how the bounds are certified.
