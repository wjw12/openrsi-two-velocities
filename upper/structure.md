# Simple radial crossing and multipliers on the plane

Use $C=\operatorname{diag}(c_1,c_2)$ with $c_j=(13\mp\sqrt{19})/30$, $B$ any real orthonormal frame of the plane perpendicular to $(1,1,1)$, and $P(h)=B^t\operatorname{diag}(h)B$. Write $W_e=\Re W$, $W_o=\Im W$, $(M(d)W)_b=P(d_b)W_b$, $D=\partial_t+iC\partial_X$. All spaces and pairings below are real, with dot product on the real and imaginary components. A control $d\in H=L^2(\mathbb R^2;\mathbb R^6)$ is singular if
$$
DW=M(d)W
$$
has a nonzero distributional solution in $E=L^4(\mathbb R^2;\mathbb C^2)$. Its action is $\mathcal A(d)=\|d\|_2^2/4$.

**Theorem.** At any local action minimum on the singular set in the $H$ topology, the right and adjoint solution spaces are each one-dimensional over the reals. For any nonzero right mode $W$, there is a unique adjoint mode $V\in E$ normalized by
$$
D^*V=M(d)V,\qquad (d_b)_j=(B V_b)_j (B W_b)_j \quad(b=e,o,\ 1\le j\le3).
\tag{1}
$$
Moreover 1 is an algebraically simple eigenvalue of $D^{-1}M(d)$, and varying the control radially gives a transverse crossing. This result uses the two independent parity controls. It asserts no uniqueness of the minimizing control.

## Fredholm formulation

Write $K=D^{-1}$ for diagonal convolution with $[2\pi c_j(t+i X/c_j)]^{-1}$. This follows by rescaling the Cauchy kernel. The absolute kernels are bounded by a multiple of inverse distance, so Hardy–Littlewood–Sobolev gives $K:L^{4/3}\to E$. An entire free solution in $E$ is zero by holomorphicity and disk averaging. These facts apply to $D^*=-\partial_t+iC\partial_X$ by time reflection, with inverse $K^*$. Thus $F(d)=I-KM(d)$ has kernel precisely the right modes. The operator subtracted from the identity is compact. Approximate $d$ in $L^2$ by smooth compact controls, which gives operator norm convergence by Hölder. For bounded controls of bounded support, remove a $\delta$-neighborhood of the kernel diagonal at norm cost $O(\delta)$ by Young's inequality. The source has bounded $L^1$ norm on the unit ball, so the distant output has uniformly small $L^4$ norm. Smooth cutoffs leave a continuous kernel between bounded sets. Thus $F(d)$ is Fredholm of index zero. For $\eta\in\ker F(d)^*\subset L^{4/3}$ one has
$$
V=K^*\eta,\qquad \eta=M(d)V .
$$
This gives an isomorphism to the adjoint solutions by free uniqueness and the symmetry of $M$.

## A pairing lemma at the stated regularity

For every nonzero right and adjoint pair $W,V$, there is a parity $b$ on which both are nonzero on a common set of positive measure. We give details because neither continuity nor a common isotropic velocity is assumed.

Both fields are locally in $W^{1,4/3}$. After local cutoff, the right side is in $L^{4/3}$ and the derivatives of the free inverse are bounded there by the Calderón–Zygmund multiplier theorem, since the derivative symbols are smooth and homogeneous of degree zero away from frequency zero.

First we show continuation from an open disk. Let $L=D$ or $D^*$, and let $\phi$ be real quadratic with $\Delta_j\phi=(\partial_t^2+c_j^2\partial_X^2)\phi\ge0$ for both speeds. Then for compactly supported $f\in W^{1,4/3}\cap L^4$,
$$
\|e^{\tau\phi} f\|_4\le C_0\|e^{\tau\phi} L f\|_{4/3},\qquad \tau\ge0.
\tag{2}
$$
For a smooth test field and fixed output point $Z_0$, take $\zeta=\pm t+iX/c_j$ with the sign corresponding to $L$. The polynomial $\phi-\tfrac14(\Delta_j\phi)|\zeta-\zeta_0|^2$ is harmonic in this coordinate and is the real part of a holomorphic polynomial $p$. Apply the free inverse to $L_j(e^{\tau p}f_j)=e^{\tau p}L_j f_j$. The real part of $p$ equals $\phi$ at $Z_0$ and is bounded above by $\phi$ everywhere. Absolute values and fractional integration prove (2), with an approximation on fixed compact support for the indicated spaces.

If $L f=M(d)f$ and $f=0$ on a disk of radius $R$, use orthonormal coordinates $x,y$ centered at a boundary point with disk center $(-R,0)$. Set $\phi=-x+A x^2-2y^2/R$, choosing $A$ large enough for both Laplacians by positive definiteness. Near zero take $|x|<R$ and $A|x|<1/2$. Outside the disk, $\phi<0$ except at zero. For $x<0$ this follows from $y^2\ge 2R|x|-x^2\ge R|x|$. Take a cutoff equal to one around zero and supported in a ball so small that $C_0\|M(d)\|_{L^2(\mathrm{ball})}<1/2$, using the pointwise operator norm. Apply (2) to the cutoff field and absorb the coefficient term by Hölder. On the support of derivatives of the cutoff outside the disk, $\phi\le-\gamma<0$. Hence the weighted norm is $O(e^{-\tau\gamma})$ and $f=0$ where the cutoff is one and $\phi>-\gamma/2$. A finite cover of a putative maximal concentric disk's boundary contradicts its maximality. This proves continuation.

Next $W_e$ and $W_o$ overlap on a set of positive measure. Otherwise on $\{W_e=0\}$ the real equation gives $\partial_X W_o=0$ almost everywhere since derivatives of a Sobolev function vanish almost everywhere on its zero set (use absolute continuity on lines). On $\{W_o=0\}$ the same derivative vanishes directly. Interchanging parities gives $\partial_X W=0$, contradicting $L^4$ and nontriviality.

If the pairing lemma fails, $V=0$ almost everywhere where both parts of $W$ are nonzero. Choose a point $Z_*$ of that set with the $L^4$ Lebesgue point property for $W$ and finite Lebesgue value of $|\nabla W|^{4/3}$. On $1<|Y|<2$, $W(Z_*+\rho Y)\to W(Z_*)$ in $W^{1,4/3}$ as $\rho\downarrow0$, since the rescaled gradients have norm $O(\rho)$. Integrating in polar coordinates and applying one-dimensional Sobolev embedding gives a positive measure set of radii on which both parts of $W$ stay nonzero around the entire circle. For almost every such radius, Fubini gives $V=0$ on the circle, and the angular slices agree with the traces from the disk. This trace fact also follows by smooth approximation in the larger disk and taking a subsequence converging in angular Sobolev norm for almost every radius. On the resulting disk $A$ the zero extension $\mathbf1_A V$ has weak derivatives $\mathbf1_A\nabla V$ by the zero trace. Applying (2) at $\tau=0$ yields
$$
\|\mathbf1_A V\|_4\le C_0\|M(d)\|_{L^2(A)}\|\mathbf1_A V\|_4.
$$
For small $\rho$ the factor is below one. The resulting zero disk and continuation contradict $V\ne0$.

## Multipliers for every choice of right mode

Fix any nonzero kernel vector $W$ at the local minimum. Differentiate $(d,W)\mapsto F(d)W$ from $H\times E$ into $E$. Its derivative
$$
(h,Z)\mapsto F(d)Z-KM(h)W
$$
is onto. Its range contains the closed finite-codimensional range of $F(d)$, hence is closed. An annihilator would give an adjoint mode $V=K^*\eta$ with $(BV_b)_j(BW_b)_j=0$ almost everywhere for every site and parity. Each nonzero vector in the column plane of $B$ has at least two nonzero coordinates, so two such vectors cannot have disjoint support. The pairing lemma forces $V=0$. The kernel of the derivative is complemented, since one can invert $F(d)$ on a complement of its finite-dimensional kernel and use finitely many control directions to fill the cokernel.

Near $(d,W)$ the constraint is therefore a smooth submanifold. The objective $\|d\|_2^2/2$ has a constrained local minimum there because the field stays nonzero. The multiplier rule gives $\eta\in\ker F(d)^*$ such that, absorbing a sign,
$$
\langle d,h\rangle_H=\langle\eta,KM(h)W\rangle=\int V\cdot M(h)W\quad(h\in H).
$$
This proves (1) for some $V$ and **every** choice of nonzero $W$.

The latter quantifier proves simplicity. Choose bases of both finite-dimensional kernels and fix representatives of those basis fields. All identities (1) hold simultaneously outside a single null set. Indeed the differences between their two sides lie in the finite-dimensional span of the control and all products of basis fields. The linear relations among the corresponding representatives that vanish in $L^2$ have a finite basis, so discard the null sets for just these relations. If the right kernel had dimension at least two, evaluation of $(BW_b)_j$ at any remaining point would be a real linear functional with a nonzero vector in its kernel. Applying (1) to that vector gives $(d_b)_j=0$ there. Repeat for each site and parity. This forces $d=0$, excluded by free uniqueness. Index zero gives the adjoint dimension, and (1) fixes the multiplier scale.

Finally
$$
\langle\eta,W\rangle=\int V\cdot M(d)W=\|d\|_2^2>0.
$$
Thus $W\notin\operatorname{ran} F(d)$, excluding a generalized eigenvector. Along $(1+s)d$ the derivative of $F$ applied to $W$ is $-W$, giving the stated transversality.

The pairing argument and conditional simplicity result originate in earlier private work on the same problem. The proof here uses a submersion for each right mode and simultaneous site identities in place of a determinant argument. See [regularity](regularity.md) and [stability](stability.md) for further consequences.
