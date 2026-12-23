# Neural Control Barrier Functions

A control barrier function `h` proves that a system stays in the safe set
`{h >= 0}`. When `h` is a neural network, training only suggests that its
conditions hold. `NeuralCBF` proves or refutes them over a whole region, for MLP and
KAN barriers alike.

## Quick start

```matlab
f = @(x, u) [x(2); 9.8*sin(x(1)) + u(1)];                % inverted pendulum
cbf = NeuralCBF(h, f, Box([-0.8; -0.8], [0.8; 0.8]));    % h: NN with one output
cbf.InputSet = Box(-14, 14);
cbf.Controller = policy;                                 % optional
cbf.Initial = Box([-0.05; -0.05], [0.05; 0.05]);
cbf.Unsafe = {Box([0.72; -0.8], [0.8; 0.8]), Box([-0.8; -0.8], [-0.72; 0.8])};
r = cbf.verify();
disp(r.summary)
```

`r.result` is 1 (verified), 0 (refuted) or 2 (unknown). A refuted condition has a
counterexample in `r.conditions.<name>.counterexample`, a state that violates it when
evaluated directly.

## What is checked

| Condition | Meaning | Checked when |
|---|---|---|
| `initial` | `h >= 0` on the initial set | `Initial` is set |
| `unsafe` | `h < 0` on the unsafe set | `Unsafe` is set |
| `derivative` | `dh/dt + alpha(h) >= 0` on the safe set and a thin band around it | always |
| `containment` | `h < 0` on the faces of the domain | always |
| `input` | the controller stays in `InputSet` on the safe set | `Controller` and `InputSet` are set |

Without `containment`, a trajectory could leave the region in which the other
conditions were checked while `h` is still positive.

## Common variations

- **Controller in the loop or best input.** `Controller` is an `NN` or a function
  handle. Without one, the derivative condition asks whether some input in
  `InputSet` works at every state.
- **Barrier certificates.** `Alpha = []` requires `dh/dt >= 0` near `{h = 0}` only.
- **Other sign convention.** `SafeWhen = 'nonpositive'`.
- **Class-K functions.** `Alpha = 2`, or a handle such as `@(h) h^3`. A handle that is positive at 0 is
  refused, because `h` could then decrease at the edge of the safe set.
- **Regions.** `Box`, `HalfSpace`, a function `r` with `r(x) <= 0` inside, or a cell
  array of these.

The dynamics are evaluated on numbers and on CORA `interval` objects, so use
functions that CORA supports, and prefer `x(1)^2` to `x(1)*x(1)`. A `NonLinearODE`
plant can be passed directly.

Supported layers: `FullyConnectedLayer`, `ReluLayer`, `LeakyReluLayer`, `TanhLayer`,
`SigmoidLayer`, `SiLULayer` and `KANLayer`, connected one after another.

## Choosing the bounds

By default, `cbf.verify()` also bounds each condition as a whole by a linear function of
the state, in the style of CROWN. `cbf.verify(struct('bounds', 'interval'))` bounds the
gradient and the dynamics separately. That is cheaper per box but needs more boxes. Both
are sound and gave the same verdicts on all 15 benchmark problems. With a controller in
the loop, the linear bounds need about a third of the boxes for most barriers. With two
states, run times are similar.

## Limits of the guarantee

- The search splits the domain, so its cost grows quickly with the number of states.
- For barriers with kinks (ReLU, order-1 KANs) and no controller, one input must
  satisfy the derivative condition for the gradients on all sides of a kink. If the
  sides need different inputs, the result is unknown.
- Whether the best inputs can be combined into a Lipschitz feedback law is a separate
  question.
- Bounds are padded for rounding errors. Directed rounding is not used.

## Run the examples

```matlab
cd code/nnv/examples/NNCS/NeuralCBF
verify_pendulum_CBF
T = benchmark_NeuralCBF
```

See {doc}`/theory/kan-cbf` for the argument behind the conditions.
