# An upper witness and stationary controls for two velocities

For the [plane problem](../problem.md), a fixed field with both channels complex gives **J ≤ 10.621484**. The interval [10.6214209, 10.6214836] encloses this field's action alone. Its lower endpoint has no implication for the infimum. The [proof](upper.md) includes the profile, axis behavior, tail bound, quadrature and arithmetic assumptions.

Reproduce the interval certificate and independent six-control quadrature with C++17, Python 3, NumPy and SciPy. From this directory run

    sh replay.sh

The program prints the interval with exact hexadecimal endpoints, then the Cartesian quadrature order, cost and maximum nodal equation residual. Compare [the saved run](replay.txt). For the enclosure alone use

    g++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off enclose.cpp -o enclose
    ./enclose

Use standard IEEE binary64 as specified in the proof. Neither certificate command requires the optimizer. The upper witness and the stationary-control results are independent. No optimality of the witness is claimed.

* [Simple crossing and multipliers](structure.md) applies at every local minimum under the stated distributional hypotheses.
* [Decay and identities](regularity.md) shows that the multiplier equations force smoothness, inverse-radius mode decay, quadratic control decay and integral identities.
* [Stability](stability.md) gives a local analytic reduction. Assuming strong compactness of minimizing sequences up to scaling and translation, it also gives a power-law distance estimate to the set of minimizers and excludes nonminimal stationary values sufficiently close to the minimum. The exponent and the gap are non-effective.

These results do not settle the requested bracket or decide the competition with lattice controls. See the [registered checks](gates.md), [work log](log.md) and [selected tool excerpts](trace/excerpts.md).
