# KANs and Neural Barrier Functions

This page explains how NNV bounds Kolmogorov-Arnold networks and how `NeuralCBF`
verifies barrier functions. For usage see {doc}`/examples/kan` and
{doc}`/examples/neural-cbf`. The KAN methods are from B. Wooding and T. T. Johnson,
*Formal Verification of Kolmogorov-Arnold Networks* (ICLR 2027).

## The layer

A KAN layer with $P$ inputs and $Q$ outputs computes

$$y_q = \sum_{p=1}^{P} \varphi_{q,p}(x_p), \qquad
\varphi_{q,p}(x) = w_{q,p}\,\mathrm{silu}(x) + \sum_i c_{q,p,i}\, B_{i,k}(x),$$

where $B_{i,k}$ are the B-splines of order $k$ on a grid of $G$ cells extended by
$k$ knots on each side. Three facts shape the analysis.

**There are $QP$ nonlinearities, not $Q$.** Relaxing each one separately costs a
factor of $P$ over an MLP layer.

**They share their inputs.** The $Q$ edges that leave input $p$ read the same scalar
$x_p$ and change piece at the same knots. Splitting $x_p$ at the knots resolves all
of them together, so the number of cells is at most $\prod_p (\text{pieces of } x_p)$,
whatever $Q$ is.

**The sum is linear**, so aggregation is an exact affine map.

## Certified edge bounds

On each knot cell the spline is one polynomial, whose coefficients `KANSpline` obtains
by differentiating the spline repeatedly. All methods need, for some slope $s$, numbers
$\ell, u$ with $s x + \ell \le \varphi(x) \le s x + u$ on an interval.

Sample each piece at $x_0 < \dots < x_m$ with step $\delta$, and let $M_2$ bound
$|\varphi''|$ on it. Between two samples, a $C^2$ function differs from its chord by at
most $M_2 \delta^2 / 8$, and an affine function takes its extremes at the ends. Hence

$$\min_i \big(\varphi(x_i) - s x_i\big) - \tfrac{M_2\delta^2}{8}
\;\le\; \varphi(x) - s x \;\le\;
\max_i \big(\varphi(x_i) - s x_i\big) + \tfrac{M_2\delta^2}{8}.$$

Subtracting $s x$ does not change the second derivative, so the
same samples and margins are valid for every slope. For a spline of order 1 without base branch
$M_2 = 0$: the bound is exact and needs no special case. $M_2$ follows from the
polynomial coefficients and
$|\mathrm{silu}''(x)| \le \max(2, |x|) / (4\cosh^2(x/2))$.

This differs from the paper, which uses a first-order Lipschitz margin. The
second-order margin is smaller for the same number of samples.

## Star sets

For a star $\{c + V\alpha : C\alpha \le d\}$ and one cell, each edge becomes
$\varphi_{q,p}(x_p) = s_{q,p} x_p + \delta_{q,p}$ with
$\delta_{q,p} \in [\ell_{q,p}, u_{q,p}]$.

- **Exact.** If all edges are affine on the cell, $\ell = u$ and the image is one
  affine map. The union over all cells is the exact image of the layer.
- **Split and relax** (`SplitKnots = true`). Split at the knots, then add one predicate
  variable per relaxed edge.
- **One star** (`SplitKnots = false`). As before, over the whole range of $x_p$.

With `Tighten`, the range $\varphi_{q,p}(x_p) \in [\underline\varphi, \overline\varphi]$
is added as two more constraints per edge. Without it, the variables of one output
appear only through their sum, so one variable per output is just as tight.

Zonotopes use the chord slope and one new generator per output.

## Barrier conditions

Let $\dot x = f(x) + g(x)u$ on a box $X$, let $h$ be a scalar network, and let
$\mathcal C = \{x \in X : h(x) \ge 0\}$. With $\varepsilon$ = `Band`, `NeuralCBF`
checks

1. $h \ge 0$ on the initial set and $h < 0$ on the unsafe set;
2. $\dot h(x) + \alpha(h(x)) \ge 0$ for all $x \in X$ with $h(x) \ge -\varepsilon$, or, for
   `Alpha = []`, $\dot h(x) \ge 0$ for all $x$ with $-\varepsilon \le h(x) \le 0$;
3. $h < 0$ on the faces of $X$.

Here $\dot h = \nabla h \cdot (f + g\pi)$ for a controller $\pi$, and
$\dot h = \sup_{u \in U} \nabla h \cdot (f + g u)$ without one.

## Why they imply safety

Take the closed loop. A solution from the initial set starts in $\mathcal C$. By
condition 3 it cannot reach a face of $X$ while $h \ge 0$. Suppose $h$ became
negative. Then on some interval $h$ would fall from $0$ to a value above
$-\varepsilon$. Along the solution $h$ is Lipschitz, so it has a derivative almost
everywhere. On that interval condition 2 gives $\dot h \ge 0$, or
$\dot h \ge -\alpha(h) \ge 0$ as $\alpha(h) \le 0$ for $h \le 0$. Then $h$ cannot have
decreased, a contradiction. So the solution stays in $\mathcal C$, which does not
meet the unsafe set.

The argument needs the condition on a neighbourhood below zero, not on $\{h = 0\}$
alone. In return it needs no assumption that $\nabla h \ne 0$ on the boundary.

If $h$ has kinks, the solution may run along one, where $\nabla h$ does not exist. The
chain rule then holds for some element of Clarke's generalised gradient, the convex
hull of the limits of nearby gradients. $\dot h$ is linear in the gradient for a fixed
vector field, and NNV bounds it over all those limits, so the argument still holds.
Without a controller, the best input may differ between the two sides of a kink, and
the input for one side can lead to the other. NNV therefore asks for one input that
satisfies the condition for all limits at once, also for a kink on the edge of a box.

## Bounds

Everything is bounded over boxes, which are split until the condition is decided.

**Value and gradient together.** One forward pass carries an interval for the
activations and an interval matrix $[J]$ for their derivatives. After every layer the
activations are intersected with the mean-value form
$h(c) + [J](x - c)$, whose error shrinks quadratically with the box. For KAN layers the
derivative of each edge is bounded like the edge itself, from samples of $\varphi'$
and a bound on $\varphi'''$.

**Derivative along the flow.** Multiplying $[J]$ by the vector field treats the
components of the gradient as independent. At a kink they jump together, and the
product stays too loose however small the box is. NNV therefore splits the vector
field into its midpoint $\bar F$ and a remainder, and propagates $J \bar F$ through the
network as one quantity, in affine arithmetic: each unit whose kink lies in the box
contributes one symbol $e_i \in [-1, 1]$, shared by all later uses of that unit. In a
KAN layer of order 1, the edges leaving an input share the symbol. The remainder is
multiplied by $[J]$ and vanishes with the box.

**The condition as a whole.** The bounds above treat the gradient and the vector field
separately. Where they do not decide a box, NNV bounds the whole left-hand side of the
derivative condition by one linear function of $x$ (option `bounds = 'linear'`, the
default), as bound-propagation verifiers do for the output of a network:

1. *Vector field.* Interval forward differentiation of the user's function
   (`DualInterval`) gives $F(x) = F(c) + A(x - c) + e$ with $|e| = O(r^2)$ for a box of
   radius $r$.
2. *Barrier and its derivative.* A CROWN backward pass runs through $h$ and through
   $J(x)F(c)$ together. The derivative along $F(c)$ passes an activation $\sigma$ as
   $\sigma'(y)\,t$, a product that is bounded by McCormick planes and by lines around
   $\sigma'$. This is the symbolic derivative propagation of Hu et al.
3. *Constraint.* The condition is only required where $h(x) \ge -\varepsilon$. As in
   beta-CROWN, a multiplier $\beta \ge 0$ adds this constraint to the bound. The result
   is concave and piecewise linear in $\beta$, so NNV tries every breakpoint and takes
   the exact maximum.

If the dynamics use a function without a derivative rule, such as `abs`, only the
separate bounds are used.

**Best input.** Two choices are tried and the better bound counts: the input that is
best at the centre of the box, applied to the whole box, and the input that is best
for each gradient, with $\sup_u v \cdot u = v \cdot u_c + \sum_j |v_j|\, r_j$ for an input box
with centre $u_c$ and radius $r$.

**Counterexamples.** Candidate states are evaluated directly, without bounds, and
only a state that violates the condition there is reported.

## References

- H. Hu, Y. Yang, T. Wei, C. Liu, "Verification of Neural Control Barrier Functions with Symbolic Derivative Bounds Propagation," CoRL 2024, PMLR 270
- N. Vertovec, F. B. Mathiesen, T. Badings, L. Laurenti, A. Abate, "Scalable Verification of Neural Control Barrier Functions Using Linear Bound Propagation," L4DC 2026, PMLR 331
- S. Wang et al., "Beta-CROWN: Efficient Bound Propagation with Per-neuron Split Constraints for Neural Network Robustness Verification," NeurIPS 2021
- H. Zhang, J. Wu, Y. Vorobeychik, A. Clark, "Exact Verification of ReLU Neural Control Barrier Functions," NeurIPS 2023
