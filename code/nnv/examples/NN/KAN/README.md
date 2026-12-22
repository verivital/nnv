# Kolmogorov-Arnold networks (KANs)

KANs have a learned B-spline on every edge and a plain sum at every node. NNV
verifies them with `KANLayer`, like any other layer.

| File | Content |
|---|---|
| `verify_KAN.m` | Reachable sets and robustness of a trained KAN |
| `benchmark_KAN.m` | All methods on 120 queries with known answers |
| `networks/` | Trained networks for `load_KAN_from_mat` |

```matlab
verify_KAN
T = benchmark_KAN      % or benchmark_KAN(6) for every 6th query
```

## Your own network

Build it from parameters:

```matlab
% coefs: outputs x inputs x (G + k),  grid: inputs x (G + 2k + 1) knots
net = NN({KANLayer(coefs1, grid1, 3, base1), KANLayer(coefs2, grid2, 3, base2)});
```

or export an efficient-kan or pykan model from Python with
[n2v](https://github.com/sammsaski/n2v):

```python
from n2v.utils import convert_kan, save_kan
save_kan(convert_kan(model), "net.mat")
```

```matlab
net = load_KAN_from_mat('net.mat');
```

Reference: B. Wooding and T. T. Johnson, "Formal Verification of
Kolmogorov-Arnold Networks", ICLR 2027.
