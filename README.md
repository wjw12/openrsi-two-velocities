# Two velocities, two real controls

## What can be checked

The current bracket is $4.59\le J\le10.621484$. Imposing $d_e=d_o$ raises the lower bound to 12.17. The restricted infimum therefore exceeds the unrestricted one by at least **1.548516**. The requested width for the unrestricted problem is 0.10. The following commands run the main calculations from this directory, with Python 3.12, NumPy, SciPy and a C++17 compiler. Keep Python assertions enabled.

    python lower/floor.py
    python lower/sphere.py
    python lower/parity.py
    sh upper/replay.sh

* [Scalar reduction](lower/lower.md) gives 4.238. [An extremal family](lower/extremal.md) shows exactly where the one-speed bound is sharp. [Sphere argument](lower/spherical.md) gives the stronger floor with real parity controls. Its integer calculation covers all diagonal costs.
* [Mixed-phase trial](upper/upper.md) and [replay](upper/replay.txt) give the upper bound. The interval enclosure applies to the specified decimal coefficients and arithmetic environment. A direct reconstruction checks the PDE independently. The search missed the goal below 10 and passed the intermediate goal below 11.3.
* [Compactness](compact.md) verifies the global hypothesis used for [stability](upper/stability.md). [Simplicity](upper/structure.md) and [regularity](upper/regularity.md) constrain all minimizers. There is no proof of uniqueness or an effective error bar for a stationary trial.
* [Quantitative common-field bound](lower/parity.md) couples the two component masses before taking norm bounds. [Parity exclusion](parity.md) rules out even a pointwise choice among equal fields, opposite fields and either absent parity near the infimum.

## Relation to the lattice

Use the accompanying problem statement. A chain with intratriangle hopping −1 and hoppings −0.35, −0.20 and −0.10 between corresponding vertices of adjacent triangles has Bloch matrix $I-\mathbf1\mathbf1^t-\mathrm{diag}(0.7,0.4,0.2)\cos k$. At $k=\pi/2$ the energy-one doublet is perpendicular to the all-ones vector. First-order compression gives the two speeds in the question. The real part of $i^jW$ samples alternating signs of the real component on even cells and the imaginary component on odd cells. This motivates the projected diagonal controls and averaging the two quadratic costs. We study the plane equation itself. No equivalence to an optimal lattice sign exponent or practical simulation time is assumed.

## Analytical bounds

The scalar inverse of $\partial_t+i\partial_y$ is convolution with $1/[2\pi(t+iy)]$. Its absolute kernel maps $L^{4/3}$ to $L^4$ with norm $1/\sqrt\pi$ by sharp HLS. Replacing this by $1/\pi$ for the complex kernel uses [Seo, Corollary 1.2](https://arxiv.org/abs/2611.37607), conditional on that preprint. There is no homogeneous ambiguity in $L^4$ by holomorphicity and the mean value inequality. Scaling $X=c_j y$ multiplies the bound by $c_j^{-1/2}$. The componentwise inequalities give the same vector inequality at the slower speed by the triangle inequality in $L^2$ on output squares and Minkowski on the inputs ($4/3<2$). For any real unit vector $z$ perpendicular to $(1,1,1)$, $\sum z_i^4=1/2$ by squaring $\sum_{i<j}z_i z_j=-1/2$. Thus $\|P(d)\|_{op}\le |d|/\sqrt2$ by Rayleigh quotients. Hölder on the equation and cancellation of the nonzero solution norm give the preliminary floors $\pi c_1/2$ and, conditionally, $\pi^2c_1/2$.

For each parity write $u$ for the corresponding real part or imaginary part of $W$, $g$ for the same part of the left side. The least squared norm solving $P(d)u=g$ is
$$
 2p^2+6q^2,\qquad p=u\cdot g/|u|^2,\quad q=(-u_2,u_1)\cdot g/|u|^2.
$$
Indeed the row Gram matrix of $d\mapsto P(d)u$ in the frame along and perpendicular to $u$ has diagonal entries $|u|^2/2, |u|^2/6$ and zero cross term. Differentiate the fourth-power identity along the unit circle for the cross term and use the constant row norms squared $2/3$ of $B$ for the second diagonal. Recover $d$ by the least-norm right inverse, and set it to zero when both $u,g$ vanish.

Order the channels temporarily as fast then slow. Set $x=t,y=X/c_2,r=(1+x^2+y^2)^{-1}$. For $W=r(x-iy,1)$ the two $(p,q)$ pairs are $(0,-2r)$ and $(0,2r c_1/c_2)$ almost everywhere. Integrating $r^2$ gives $\pi$ in these coordinates. This proves the quoted analytic upper bound after exchanging components back.

## Numerical evidence

For the improved trial use slow then fast, $y=X/c_1$ and $W=(xF-iyV,H)$. The explicit rational functions are in field() in check.py. With $h=(x^2-y^2)r$, $|h|\le1-r$, one has $F/r\ge1-.944627r+1.59028r^2>.85$, $V\ge F$ and $H\ge0.59(1.3440939)/(1+4.97287(x^2+.4012992y^2))$. Hence $W$ belongs to $L^4$. The leading derivative of the first component cancels at infinity. Direct differentiation gives $|\Re DW|=O((1+|x|)r^2)$ while $|\Re W|$ is bounded below by a positive constant times $r\sqrt{1+x^2}$. Both imaginary derivatives in $\Im DW$ are $O(|y|r^2)$, so division by $|y|V$ also gives $O(r)$. The squared controls are integrable. The line $y=0$ has measure zero.

Run with Python, NumPy and SciPy from this directory.

    python plane.py
    python expanded.py
    python check.py

The first registered search **failed** the 11.8 cutoff at 11.80121. The expanded search **passed** at 11.53868 on the 640 grid. The first two scripts print grid size, elementary solution, previous six-parameter trial and new trial costs. Optimizer runs can differ by platform. The fixed-profile check uses complex-step differentiation of real components, explicit inversion of the row Gram matrix and Gauss–Legendre integration after a tangent map. Its columns are order, cost and maximum equation residual at the nodes. Neither grid differences nor nodal residuals certify integration accuracy. The earlier six-parameter trial came from a private audit. We have included its coefficients for comparison.

The later [interval enclosure](rigor.md) bounds the fixed trial cost independently of grid convergence.

[Problem statement and sources](problem.md) · [Work log](log.md) · [Selected Codex tool records](trace/excerpts.txt)

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
