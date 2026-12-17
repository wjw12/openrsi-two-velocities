# Stability of nearly minimizing singular controls

Work with the plane spaces, operators and action in [structure.md](structure.md). Let $\mathcal M$ be the set of global minimizers and $J$ the infimum.

**Local conclusion.** Near each local minimizer the singular controls form a real analytic hypersurface in $H=L^2$. The constrained Hessian is a positive multiple of the identity plus a compact self-adjoint operator. It is nonnegative with finite-dimensional kernel of dimension at least three. A finite-dimensional real analytic function describes all nearby stationary controls.

**Global consequence with compactness.** Suppose every minimizing sequence has a subsequence converging strongly in $H$ to a minimizer after common translations and positive isotropic dilations of the two controls. Then there are constants $\epsilon,C>0$ and $0<\theta\le1/2$ such that every singular $d'$ with $\mathcal A(d')<J+\epsilon$ lies on a smooth portion of the singular set and satisfies
$$
\operatorname{dist}_H(d',\mathcal M)\le C\big(\mathcal A(d')-J\big)^\theta .
\tag{1}
$$
In the same range all stationary controls for the action on that set are global minimizers. In particular nonminimal stationary values stay a positive distance above $J$. The constants are non-effective. No uniqueness modulo symmetries or quadratic stability is assumed.

## The local chart and Hessian

Fix a local minimizer $d$, put $A_h=KM(h)$ and use the right and dual vectors $W,\eta$ of [structure.md](structure.md). Let $n=\|d\|_2^2=\langle\eta,W\rangle>0$. Split the field space as $\mathbb R W\oplus E_0$ with $E_0=\ker\eta$, and use projection $Q=I-W\langle\eta,\cdot\rangle/n$ onto the second factor. The map $I-A_d$ is invertible on $E_0$ by simplicity and the Fredholm property. Put $R=((I-A_d)|_{E_0})^{-1}Q$.

For small $h\in H$ solve
$$
A_{d+h}(W+Z)=\lambda(h)(W+Z),\qquad Z\in E_0
$$
near $(Z,\lambda)=(0,1)$. The linearization in $Z,\lambda$ is an isomorphism by the splitting, so $Z$ and $\lambda$ are analytic. There is no competing eigenvalue near 1. In fact the projected equation on $E_0$ remains invertible in the complementary variable. Any eigenvector near that spectral value must have nonzero first coordinate and after normalization has small complementary variable. Differentiation gives
$$
\lambda'(0)h=\langle d,h\rangle_H/n,\qquad Z'(0)h=R A_h W,\qquad
\lambda''(0)[h,h]=2\langle\eta,A_h R A_h W\rangle/n.
$$
Here we used the multiplier formula $\langle\eta,A_h W\rangle=\langle d,h\rangle_H$.

Use $T=d^\perp\subset H$. All nearby singular controls are parametrized analytically by
$$
\Gamma(h)=(d+h)/\lambda(h),\qquad h\in T.
$$
Indeed decompose a nearby control uniquely as $s(d+h)$, $h\in T$, $s$ near one, and use singularity to get $s\lambda(h)=1$. The derivative of the chart at zero is the inclusion. Set
$$
\Phi(h)=2\big(\mathcal A(\Gamma(h))-\mathcal A(d)\big)
        =\tfrac12\left((n+\|h\|_2^2)/\lambda(h)^2-n\right).
$$
The quadratic form of the Hessian on $T$ is
$$
\Phi''(0)[h,h]=\|h\|_2^2-2\langle\eta,A_h R A_h W\rangle\ge0 .
\tag{2}
$$
The second term represents a compact symmetric form after polarization. Indeed $h\mapsto A_h W$ is compact from $H$ to $E$. Approximate the fixed $W$ in $L^4$ by bounded compactly supported fields using Hölder and fractional integration for operator norm convergence. The corresponding sources are bounded in $L^2$ on fixed bounded support. A cutoff near the kernel diagonal costs arbitrarily little in $L^2\to L^4$ by Young's inequality since the kernel is locally in $L^{4/3}$. Far output is uniformly small by the source $L^1$ bound. The remaining smooth kernel between bounded sets is compact. The other factor $h\mapsto\langle\eta,A_h\,\cdot\,\rangle$ is bounded into $E^*$. This proves the compactness assertion.

Consequently $N=\ker\Phi''(0)$ is finite-dimensional, and the Hessian is bounded below by a positive multiple of the identity on $N^\perp$ in $T$. There are at least three null directions. The paths from translations and dilations $d(Z)\mapsto s d(s Z)$ preserve singularity and the action and are differentiable in $H$ by [decay](regularity.md). Their tangents $\partial_t d,\partial_X d,d+Z\cdot\nabla d$ lie in $N$ by (2) and nonnegativity. A vanishing nontrivial linear combination would imply invariance under a translation flow or homogeneity of degree $-1$ about some center. Neither permits a nonzero $L^2$ field.

## Finite-dimensional reduction

Write $h=x+y$ in $N\oplus N^\perp$. Solve $\nabla_y\Phi(x+y)=0$ locally as $y=Y(x)$ by the analytic implicit function theorem and coercivity. The function $f(x)=\Phi(x+Y(x))$ is analytic, nonnegative in a neighborhood of zero and $f(0)=0$. Nearby stationary points correspond precisely to $y=Y(x)$ and $f'(x)=0$. By continuity of the Hessian there is $a>0$ such that
$$
\Phi(x+y)\ge f(x)+a\|y-Y(x)\|_2^2
$$
on a sufficiently small neighborhood.

Use the finite-dimensional Łojasiewicz gradient and distance inequalities, for example [Feehan, Theorem 1 and Corollary 4(1), Eq. (1.7)](https://arxiv.org/abs/1708.09775) ([journal](https://doi.org/10.2140/gt.2019.23.3273)). The gradient inequality forces $f=0$ at every nearby critical point. The distance inequality then gives $\operatorname{dist}(x,\{f=0\})\le C f(x)^\theta$ locally for some $0<\theta\le1/2$, with zeros taken inside the reduction neighborhood. The identically zero case is immediate. The analytic maps $\Gamma,Y$ are locally Lipschitz. Comparing $\Gamma(x+y)$ with $\Gamma(x_0+Y(x_0))$ at nearby zeros $x_0$ now gives (1) locally whenever $d$ is a global minimizer. In this case the controls corresponding to the zeros all have action $J$. The same argument at any local minimizer proves constancy of nearby stationary values.

## Uniformization under the stated compactness hypothesis

Translations and positive isotropic dilations act by linear isometries on $H$ preserving the singular set and its action. For dilations the right mode transforms by $W(Z)\mapsto s^{1/2} W(s Z)$. Balls centered at minimizers on which the local statements hold, together with their images under these isometries, cover $\mathcal M$. Finitely many such families of balls suffice. To see this, project onto the orbit pseudometric space with distance given by infimum over isometries in this group. The hypothesis applied to sequences in $\mathcal M$ gives sequential compactness in that pseudometric, hence compactness after identifying points at zero distance. The projected balls are exactly open balls there. Take the smallest exponent and largest constant over a finite subcover, restricting the action gap to be at most one. If singular controls of arbitrarily small action gap lay outside this union, compactness would put a transformed subsequence in an open ball around its limit, a contradiction. This proves both uniform claims.
