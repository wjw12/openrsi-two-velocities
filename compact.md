# Attainment and strong compactness on the plane

Write $D=\operatorname{diag}(D_1,D_2)$ as in the problem and $M(d)$ for the real-linear right hand side acting on W, with both controls included in d. A minimizing sequence, after normalizing $\|W_n\|_4=1$, translating, dilating and taking a subsequence, converges strongly in $L^2$ for d and strongly in $L^4$ for W to a minimizing pair. This is an attainment argument for the specific continuum question adapted from our earlier unpublished work. It supplies no rate for a finite-box approximation.

The scalar free inverses $K_j$ are bounded $L^{4/3}\to L^4$ by the absolute-kernel estimate in [the lower bound](lower/lower.md). The only $L^4$ homogeneous solution is zero. Also $\partial_\alpha K_j$ acts boundedly on $L^{4/3}$ by the standard smooth homogeneous Fourier multiplier theorem. Thus, with K the diagonal inverse,
$$
 W_n=K M(d_n) W_n,\qquad
 \|\nabla W_n\|_{4/3}\le C\|d_n\|_2\|W_n\|_4\le C'.
$$
We explain the nonvanishing step to avoid assuming a profile decomposition. For a field w with these bounds put
$$
 b(w)=\sup_{a\in\mathbb R^2,R>0}R^{1/2}
 \left|\mathop{\mathrm{avg}}_{B_R(a)} w\right|.
$$
Hölder bounds b by a fixed multiple of the fourth norm. At Lebesgue points, telescoping the ball averages down from R and using the ball Poincaré inequality gives
$$
 |w(a)|\le b(w)R^{-1/2}+C R\,\mathcal M(|\nabla w|)(a)
$$
where $\mathcal M$ is the centered maximal operator. Optimize in R, raise to the fourth power and integrate. The Hardy–Littlewood maximal inequality gives $\|w\|_4^4\le C b(w)^{8/3}\|\nabla w\|_{4/3}^{4/3}$, including the zero cases by taking limits.

Thus $b(W_n)$ stays bounded away from zero. Choose balls realizing at least half this supremum and use
$$
 \widetilde W_n(z)=R_n^{1/2} W_n(a_n+R_n z),\qquad
 \widetilde d_n(z)=R_n d_n(a_n+R_n z).
$$
Both norms and the equation are preserved while the mean vector on the unit ball has norm bounded below. Drop tildes. Extract weak limits in the two spaces. The limiting W is nonzero by convergence of the finite-dimensional mean. On bounded balls local Sobolev compactness gives strong $L^2$ convergence of W along a common subsequence. Hence the weak control times the strong field passes to the distributional limit, and the limit pair is admissible. Lower semicontinuity and the definition of the infimum force convergence of the control norms and therefore strong $L^2$ convergence.

Finally, $KM(d)$ for fixed d is compact on $L^4$. Approximate d in $L^2$ by bounded compactly supported controls, giving operator norm approximation. For each approximant the images of the unit ball are bounded in local $W^{1,4}$ by the derivative multipliers and local fourth norm bound. Their tails are uniformly $O(1/|z|)$ by the kernel formula and the uniform first norm of the compact sources. Local compactness and uniform fourth-power tail integrability give the assertion. Since $W_n-KM(d) W_n\to0$ in $L^4$, the fields converge strongly as well. In particular the minimizer has norm one.

The convergence of the gradients in $L^{4/3}$ follows from the same multiplier estimate applied to the converging products. None of these statements implies uniqueness after removing translations and dilations.
