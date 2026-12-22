# Neural control barrier functions

`NeuralCBF` proves or refutes the conditions of a control barrier function given
by a neural network: an MLP with ReLU, leaky ReLU, tanh, sigmoid or SiLU units, or
a KAN.

| File | Content |
|---|---|
| `verify_pendulum_CBF.m` | KAN and tanh barriers for an inverted pendulum |
| `benchmark_NeuralCBF.m` | Five architectures on two plants |
| `networks/`, `load_barrier.m` | The barrier networks |

```matlab
verify_pendulum_CBF
T = benchmark_NeuralCBF
```

## Benchmark verdicts

The networks were fitted by regression, which gives no guarantee, so refuted ones
are expected. n2v reaches the same verdicts on the same networks.

| Plant | Input | tanh | SiLU | ReLU | KAN, cubic | KAN, piecewise linear |
|---|---|---|---|---|---|---|
| Pendulum | best admissible | verified | verified | verified | verified | refuted |
| Pendulum | linear controller | verified | verified | verified | verified | refuted |
| Van der Pol | none | verified | verified | refuted | verified | refuted |

All refuted networks fail the derivative condition only.
