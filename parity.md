# Both the mean and the staggered field are needed

Consider the four closed linear subspaces of the six real site fields at a point,
$$
 d_e=d_o,\qquad d_e=-d_o,\qquad d_e=0,\qquad d_o=0.
$$
Let $\mathcal S$ be their union in $\mathbb R^6$. Even allowing unrestricted switching between the four choices at different points of the plane, such fields cannot attain or approach the optimal cost.

More precisely, at **every local minimum** of the action on singular controls one has $d(t,X)\notin\mathcal S$ almost everywhere. There are positive constants $\eta,\epsilon$ such that every singular control of action below $J+\epsilon$ satisfies
$$
 \int \operatorname{dist}_{\mathbb R^6}(d(t,X),\mathcal S)^2\,dt\,dX \ge \eta.
$$
Thus an optimal fluctuation needs both parities and both their sum and difference. The bound is qualitative. It puts no numerical value on the excess cost for a restricted class.

## Real analyticity

Use the [multiplier equations](upper/structure.md) and [decay estimates](upper/regularity.md). The four complex components U of W and V satisfy a constant-coefficient elliptic system with homogeneous cubic right sides involving components and their conjugates. We include a proof of real analyticity because the assertion permits pointwise switching.

Each cubic lies in $L^1$ by the decay at infinity. Away from zero frequency the Fourier transforms of the components of U are functions bounded by $C/|\xi|$, using the inverse symbols. On $|\xi|>1$ all their polynomial moments in absolute value are finite by Plancherel on arbitrarily high derivatives and Cauchy–Schwarz. The resulting functions are integrable over the plane. No distribution supported at zero can remain, since its inverse transform would be a polynomial, whereas both U and the inverse transform of these integrable functions vanish at infinity.

Let f be the sum of the absolute values of these Fourier transforms and their reflections. The product formula for the cubic system gives $|\xi| f\le C f*f*f$ almost everywhere. For $m_j=\int|\xi|^j f(\xi)d\xi/j!$, the triangle inequality and multinomial expansion give
$$
 (j+1)m_{j+1}\le C\sum_{a+b+c=j} m_a m_b m_c.
$$
Hence the moments are majorized termwise by the Taylor coefficients of the solution of $y'=C y^3$, $y(0)=m_0$, which has positive radius of convergence. Thus f has a finite exponential moment. Fourier inversion gives analyticity of the fields and the controls.

## Four exclusions

If any of the four vector equalities holds on a set of positive measure, analyticity makes it an identity. Here we use the elementary fact that the zero set of a nonzero real analytic scalar has measure zero, also obtained locally by iterating one-variable uniqueness on slices. A finite union of null sets is null, so it suffices to exclude each identity globally.

* Common controls make the equation complex linear. Then W and $iW$ are independent over the reals, contradicting simplicity.
* Opposite controls give $DW=P(d_e)\bar W$. Since $D^*=-\bar D$, the nonzero field $i\bar W$ solves the real adjoint equation $D^*V=P(d_e)\bar V$. Simplicity makes the normalized adjoint a real multiple of $i\bar W$. Its real and imaginary parts are therefore the same multiple of $W_o,W_e$ respectively. The site product formula forces $d_e=d_o$, which together with the opposite-control assumption would give the zero control.
* Neither real nor imaginary part of either W or V can vanish identically. The other part would have zero spatial derivative by the missing equation and invertibility of C, contradicting fourth-power integrability and nontriviality. By analyticity both vectors of each parity are therefore nonzero almost everywhere. After application of B each has at least two nonzero entries out of three, since the entries sum to zero. Their pointwise product cannot vanish. This excludes either missing parity.

Finally the displayed integral is continuous in the strong $L^2$ topology by the Lipschitz property of pointwise distance. It is invariant under translations and the norm-preserving dilations since $\mathcal S$ is a cone. A sequence of admissible fields with cost tending to J and integral tending to zero would, by [compactness](compact.md), yield a minimizer with zero integral, a contradiction.
