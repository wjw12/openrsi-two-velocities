# Decay and identities for stationary modes

Use the [notation and multiplier identity](structure.md). These conclusions hold whenever $W,V\in L^4$ solve the two equations with the product controls (1), regardless of minimality.

**Claim.** The fields and controls are smooth. Writing $Z=(t,X)$ and $\langle Z\rangle=(1+|Z|^2)^{1/2}$, for each derivative order $k\ge0$,
$$
|\nabla^k W|+|\nabla^k V|\le C_k\langle Z\rangle^{-1-k},\qquad
|\nabla^k d|\le C_k\langle Z\rangle^{-2-k}.
\tag{2}
$$
In particular no compact support hypothesis is needed for the integral identities below.

## Critical bootstrap

Collect $W,V$ into four complex components $U_a$ with operators $L_a=\sigma_a\partial_t+i c_{j(a)}\partial_X$, $\sigma_a=\pm1$. Their sources are real cubic polynomials in the real and imaginary components by (1). In particular the system has form
$$
L_a U_a=\sum_b A_{ab}(Z) U_b(\Phi_{ab}(Z))
\tag{3}
$$
with real-linear scalar maps $A_{ab}\in L^2$ and initially $\Phi_{ab}=I$. We allow changes of variables with uniformly bounded pullbacks on every $L^p$ used below. We also assume a bound on each right side by $C(\sum_b |U_b(\Phi_{ab}(Z))|)^3$.

For any fixed $p>4$, the componentwise free inverse maps $L^{2p/(p+2)}$ to $L^p$ by fractional integration. Split the coefficients into a bounded compactly supported part and a remainder so small in $L^2$ that the remainder followed by the free inverse contracts both $L^4$ and $L^p$ (include the pullback bounds). Applying the bounded part to the given $L^4$ fields gives a source in both required input spaces. The Neumann series for this source converges in both output spaces to the same distribution. By free uniqueness and contraction this is $U$. In particular $U\in L^8$. The cubic bound puts the right sides in $L^{8/3}\cap L^{4/3}$. The near part of the inverse kernel belongs to $L^{8/5}$ and the far part to $L^4$, giving $U\in L^\infty$. The original local polynomial system now gives smoothness by interior elliptic regularity, starting with $W^{1,p}_{\rm loc}$ for any finite $p>2$ and using the product rule.

## Inversion with different speeds

Put $z_a=\sigma_a t+iX/c_{j(a)}$. Let $I_a$ induce $z_a\mapsto 1/z_a$, so $I_a(t,X)=(t,-X)/|z_a|^2$. Its absolute Jacobian is $|z_a|^{-4}$ and it is an involution. The transformed components
$$
\widetilde U_a(Z)= z_a^{-1} U_a(I_a Z)
$$
are in $L^4$ with unchanged component norms. Off zero,
$$
L_a\widetilde U_a(Z)=-z_a^{-1}\bar z_a^{-2}(L_a U_a)(I_a Z).
$$
Each input $U_b(I_a Z)$ equals $z_b(I_b I_a Z)\widetilde U_b(I_b I_a Z)$. The changes $\Phi_{ab}=I_b I_a$ are smooth homogeneous diffeomorphisms of degree one away from zero with Jacobians bounded above and away from zero, by compactness on the unit circle. Thus the cubic factors cancel the order $|Z|^{-3}$ prefactor in absolute value. The resulting cubic expression has bounded coefficients and is of form (3) by assigning two of the three pulled-back factors to $A_{ab}$. These coefficients are in $L^2$. This construction keeps the two distinct channel coordinates.

The transformed equations hold across zero. Cut out a radius-$\epsilon$ disk. The derivative of the cutoff has $L^{4/3}$ norm $O(\epsilon^{1/2})$, so its pairing against a locally bounded test function times $\widetilde U$ tends to zero. The source lies in $L^{4/3}$. Applying the bootstrap to (3) gives bounded transformed fields, hence $|U(Z)|=O(|Z|^{-1})$ at infinity. To bound derivatives on a fixed annulus, the rescaling $U_R(Z)=R U(RZ)$, $R\ge1$, is uniformly bounded there, and solves the original local cubic system with prefactor $R^{-1}$. Interior $W^{1,p}$ estimates for $p>2$ followed by iteration on smaller annuli give uniform bounds on each derivative on the unit circle. Rescale back and apply the product identity to obtain (2).

## First moments of the variations

Write $D=L_t\partial_t+L_X\partial_X$ with $L_t=I$, $L_X=i C$. In real pairings, for $j,k\in\{t,X\}$ one has
$$
\int V\cdot L_j\partial_k W=\tfrac12\delta_{jk}\|d\|_2^2 .
\tag{4}
$$
Indeed apply $D-M(d)$ to $Z_j\partial_k W$. The result is $L_j\partial_k W+M(Z_j\partial_k d)W$. Pair with $V$ and integrate. The second term integrates to $\int Z_j d\cdot\partial_k d=-\delta_{jk}\|d\|_2^2/2$ by (1). The left side integrates to zero by the adjoint equation. The cutoff commutator in the latter argument is $O(R^{-1})$ on integration over an annulus of radius $R$ by (2). The boundary error in the integration by parts for $d$ is $O(R^{-2})$.

A further necessary condition is
$$
\int_{\mathbb R}V(t,X)\cdot W(t,X)\,dX=0
$$
for every $t$. The equations give $\partial_t(V\cdot W)+\partial_X(V\cdot i C W)=0$ by symmetry of $M(d)$ and skew symmetry of $i C$. The integral is constant by (2) and tends to zero as $|t|\to\infty$.
