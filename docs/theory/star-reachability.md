# Star Set Reachability

## Definition

A **Star set** (generalized star) is a convex polytope defined by a center vector, a set of basis vectors (generators), and linear constraints on the predicate variables:

$$S = \{ x \in \mathbb{R}^n \mid x = c + V\alpha, \;\; C\alpha \leq d \}$$

where:
- $c \in \mathbb{R}^n$ is the center (anchor) point
- $V \in \mathbb{R}^{n \times m}$ is the basis matrix (columns are generators)
- $\alpha \in \mathbb{R}^m$ is the vector of predicate variables
- $C \in \mathbb{R}^{p \times m}$ and $d \in \mathbb{R}^p$ define the linear constraints

This representation is both expressive (can represent any bounded convex polytope) and efficient for affine operations (the constraints propagate unchanged through linear layers).

## Exact Reachability (exact-star)

The **exact-star** method computes the precise reachable set by handling each ReLU neuron that straddles zero by **splitting** the Star set into two:

For a single ReLU neuron $y = \max(0, x_i)$ where the input range of $x_i$ crosses zero:

**Case 1** ($x_i \geq 0$): $y = x_i$, add constraint $x_i \geq 0$

**Case 2** ($x_i < 0$): $y = 0$, add constraint $x_i < 0$ and set the corresponding generator column to zero

The exact reachable set is the **union** of all resulting Star sets:

$$R = S_1 \cup S_2 \cup \ldots \cup S_k$$

### Complexity

The number of output Star sets grows exponentially with the number of "crossing" neurons (those whose input range straddles zero). For a layer with $n$ crossing neurons, the worst case is $2^n$ output sets.

**Mitigation strategies:**
- Empty set detection: Prune infeasible branches early via LP
- Parallel computation: Process independent branches on multiple cores
- Input set partitioning: Smaller input sets yield fewer crossings

## Approximate Reachability (approx-star)

The **approx-star** method avoids exponential splitting by computing a single over-approximating Star set at each ReLU neuron.

For a crossing neuron with input range $[l, u]$ where $l < 0 < u$:

Instead of splitting, introduce a **new predicate variable** $\beta$ and constrain:

$$y \geq 0, \quad y \geq x_i, \quad y \leq \frac{u}{u - l}(x_i - l)$$

This creates a triangular over-approximation of the exact ReLU behavior. The resulting Star set has one additional predicate variable per crossing neuron.

### Relaxation Factor

The `relaxFactor` parameter (0 to 1) controls how much LP optimization is used:

- **relaxFactor = 0**: Full LP at every neuron to compute tight bounds (most precise, slowest)
- **relaxFactor = 1**: Use estimated bounds without LP (fastest, least precise)
- **0 < relaxFactor < 1**: LP is used for a fraction of neurons

## Affine Operations

Star sets propagate efficiently through affine (linear) layers. For a fully connected layer $y = Wx + b$:

$$S_{out} = \{ y \mid y = Wc + b + WV\alpha, \;\; C\alpha \leq d \}$$

The constraints ($C$, $d$) remain unchanged -- only the center and generators are transformed. This is a key efficiency advantage of the Star representation.

## Verification via Intersection

To check if a safety property $Gx \leq g$ (HalfSpace) is satisfied:

1. Compute the reachable output set(s) $R$
2. For each output Star set $S_i$, check if $S_i \cap \{x \mid Gx \leq g\}$ is empty
3. If all intersections are empty: **SAFE** (property holds)
4. If any intersection is non-empty with `exact-star`: **UNSAFE** (counterexample exists)
5. If any intersection is non-empty with `approx-star`: **UNKNOWN** (may be spurious)

The intersection check reduces to an LP feasibility problem, which is efficient to solve.

## Cone LPs

Every relaxed neuron adds a predicate variable, so on a large graph or image the LPs above grow with the whole network. Most bounds depend on a small part of it: a graph node on its k-hop neighborhood, a pixel on its receptive field. NNV therefore solves each LP over only the predicates that its objective depends on. The result is the same, and it is automatic for every star set.

The rows added when neuron $j$ is relaxed bound $\alpha_j$ by the neuron's input, so they *belong* to $\alpha_j$. The **cone** of an objective contains its own predicates and, repeatedly, every predicate mentioned by a row that belongs to one already in the cone.

```text
Input:  objective f, constraints C α ≤ d, bounds on α
Output: min f·α

S ← predicates in f
repeat
    add to S every predicate mentioned by a row that belongs to S
    solve min f·α over S and the rows that belong to S
    fill in the other predicates, layer by layer, with values that satisfy their rows
    if this works, return the optimum
    add to S the predicates for which there was no value
until S covers more than half of the predicates; then solve the full LP
```

**Why this is exact.** Leaving rows out can only lower the minimum, so the result is always a sound bound. If the other predicates can be filled in, the solution is feasible for the full LP, so the minimum is also attained there. For the rows of a relaxation filling in always works: the earlier predicates are feasible, so the neuron's input lies within the bounds that the relaxation was built with, and some value satisfies its rows. Input half-spaces and exact splits can cut the star, and the predicates involved then join the cone.

**Many bounds at once.** A layer needs one or two bounds per neuron, and a small LP takes MATLAB little longer to solve than to set up. `lp_mins` therefore puts many cones side by side in one sparse LP. They share no variables, so the solution contains the minimum of each. All range queries of the set classes use it.

**Ties in max pooling.** Max pooling asks with a feasibility LP whether one pixel can exceed another. If the largest difference is exactly zero, for instance between two pixels that a ReLU sets to zero, the solver's tolerance decides. Both answers are sound, but they lead to different relaxations, so bounds after max pooling can differ from those of the full LP in either direction.

A dense network has cones that cover everything, and its LPs are solved as before. `examples/NN/ConeLP/cone_lp_benchmark.m` compares run time and bounds with the full LP.

## References

- H.-D. Tran et al., "Star-Based Reachability Analysis for Deep Neural Networks," FM 2019
- H.-D. Tran et al., "NNV: A Tool for Verification of Deep Neural Networks and Learning-Enabled Autonomous CPS," CAV 2020
- D. Manzanas Lopez et al., "NNV 2.0: The Neural Network Verification Tool," CAV 2023
