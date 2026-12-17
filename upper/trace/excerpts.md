# Selected Codex tool excerpts

Times are UTC on 17 December 2026. These are excerpts from tool inputs and returned data. Run wrappers, identifiers, local paths, unrelated work, prior private sources and most code are omitted. D denotes the work unit, B the Python executable. For completed computations the returned output is decoded from its JSON string. The scripts and complete proof text accompany these selections. This record covers this iteration, with the earlier conditional theorem and original enclosure method credited in the log.

**2026-12-17T07:17:35.791Z**

```
First explore mixed-phase profiles with independent angular deformations of the even and odd parts of both channels. The fast component now has a spatially varying imaginary part. Use exact cancellation in the slow tail and analytic extensions of the parity quotients at axes. At the screening stage demand agreement on an elementary profile to 10⁻⁶ and directional derivatives to 10⁻⁵ relative to max(1, derivative magnitude). Seek action <10 on independent grids agreeing within 0.003. A credible advance short of that target must reach below 11.3. A secondary assay swaps the two velocities. Fourier or angular localization beyond this class remains allowed.

A rigorous upper requires a proof of global denominator and tail control and an interval enclosure above the trial cost, within 0.005, with a second direct quadrature after reconstructing the site fields. Report the actual certified endpoint and any arithmetic assumptions. Preserve failed trials and distinguish upper tests from lower bounds. Numerical integration is the only measurement in this problem.
```

**2026-12-17T07:20:17.003Z**

```
G=2+A+B+2*X*(ax-2*A)+2*Y*(by-2*B)
        L=2*(ay-2*A-bx+2*B)
        J=2*(hx-H)-z*(K+2*Y*(ky-2*K))
        N=K+2*X*(kx-2*K)+2*z*(hy-H)
        den=X*F*F+r*H*H; e=V*V+u*K*K
        P=(F*G+H*J)/den; Q=(X*F*J-r*H*G)/den
        T=(-V*L+K*N)/e; S=(-V*N-u*K*L)/e
        f=w@(2*u*(P*P+T*T)+6*(Q*Q+S*S))
```

**2026-12-17T07:20:29.702Z**

```
sed -i 's/(.42)\\//(376\\/900)\\//' "$D/materials/search.py"
```

**2026-12-17T07:20:29.702Z**

```
$B -u ../materials/search.py
```

**2026-12-17T07:20:44.815Z**

```
bubble 0 27.340007483578074 27.34000748357808
direction 0 -44.22010088586198 -44.22010088589445
direction 1 -17.95929110793376 -17.95929110315342
direction 2 10.4944543518177 10.494454354414984
bubble 1 13.609605558413676 13.609605558413678
direction 0 -6.628149295073166 -6.62814929519584
direction 1 3.379097948154352 3.3790979472314575
direction 2 3.8290342658293355 3.8290342656566168
```

**2026-12-17T07:20:44.815Z**

```
5-28-1-1-1 iters 682 opt 10.631419741931511 grid80 10.631419622276905 min/max -3.8362842 3.744187
5-28-0.6-2-1 iters 1149 opt 10.621980671466641 grid80 10.621980612887057 min/max -3.0326665 4.1225117
5-28-1-1-0 iters 1384 opt 10.621452480286116 grid80 10.621452281117032 min/max -0.95 2.7776328
5-28-4-2-0 iters 1309 opt 10.622457513050104 grid80 10.622457406600834 min/max -2.130965 6.0734946
```

**2026-12-17T07:22:22.070Z**

```
# Direct derivative of r^z x^p y^q P, divided by r²
    def jet(p,q,z):
        M=r**(z-2)*x**p*y**q
        xx=M*(Cx+(p/x-2*z*x*r)*C)
        yy=M*(Cy+(q/y-2*z*y*r)*C)
        return M*C*r,xx,yy
```

**2026-12-17T07:22:26.436Z**

```
$B -u asym.py
```

**2026-12-17T07:22:47.349Z**

```
(1, 0, 0, 1) 141 11.09023998960868 11.090341032094086 -0.46670374422336036
(0, 0, 0, 0) 248 10.68952742800392 10.689765506424148 0.11179625203806122
(1, 0, 0.5, 5) 142 11.0902399893157 11.090340932494264 0.4666905087690381
(0, 0, 0.5, 4) 284 10.689527429281284 10.689765468082697 0.11179979773938466
```

**2026-12-17T07:23:42.029Z**

```
cp "$D/raw/5-28-1-1-0.txt" "$D/materials/profile.txt"
```

**2026-12-17T07:23:42.029Z**

```
A G=2+D[0]+D[1]+2*X*(dx[0]-2*D[0])+2*Y*(dy[1]-2*D[1]);
    A L=2*(dy[0]-2*D[0]-dx[1]+2*D[1]);
    A J=2*(dx[2]-H)-z*(K+2*Y*(dy[3]-2*K));
    A N=K+2*X*(dx[3]-2*K)+2*z*(dy[2]-H);
    A d=X*F*F+r*H*H, e=V*V+X*r*K*K;
    A odd=2*X*r*sq((K*N-V*L)/e)+6*sq((V*N+X*r*K*L)/e);
    A jac=s/(1+u*u);
```

**2026-12-17T07:24:08.619Z**

```
cd ../materials; time ../raw/enclose & pid=$!; $B -u check.py; wait $pid
```

**2026-12-17T07:24:25.330Z**

```
164 10.62145230805628 1.7763568394002505e-15
320 10.621452275287588 2.4424906541753444e-15
640 10.621452272995974 2.220446049250313e-15
boxes 18137, enclosure [10.621157870594613,10.621746731433891], exact endpoints [0x1.53e086787b6b7p+3,0x1.53e55966bce92p+3]

real	0m2.684s
user	0m2.679s
sys	0m0.004s
```

**2026-12-17T07:28:27.705Z**

```
Separately, conditional on a local minimum among singular controls in the L² topology, prove one-dimensionality over the reals of the right and adjoint kernels and a Euler–Lagrange equation under the original distributional hypotheses. The conditional statements are present in prior private work. Seek a shorter argument after establishing a pairing lemma. As extensions test whether the multiplier system forces boundedness and smoothness, inverse-radius decay, a simple radial crossing and integral constraints. Check each extension under the same assumptions or state the gap.
```

**2026-12-17T07:29:13.585Z**

```
../../tools/lit/lit find 'Lojasiewicz distance inequality analytic functions' --kind any
```

**2026-12-17T07:29:26.442Z**

```
../../tools/lit/lit fulltext 10.2140/gt.2019.23.3273 --grep 'Corollary 4 \\(|dist\\(x|Corollary 5 \\('
```

**2026-12-17T07:29:31.575Z**

```
grep -n -A85 'Corollary 4 (Łojasiewicz distance' "$D/raw/lit/text/"10.2140* | head -65
```

**2026-12-17T07:29:44.793Z**

```
For the second variation test whether the local singular set admits an analytic chart with Hessian equal to a positive multiple of the identity plus a compact operator. Conditional on strong compactness of minimizing sequences up to translations and scale, seek a uniform distance inequality in terms of the action gap and exclusion of nonminimal stationary values near the infimum. No computable exponent is required here.
```

**2026-12-17T07:30:41.960Z**

```
The latter quantifier proves simplicity. Choose bases of both finite-dimensional kernels and fix representatives of those basis fields. All identities (1) hold simultaneously outside a single null set. Indeed the differences between their two sides lie in the finite-dimensional span of the control and all products of basis fields. The linear relations among the corresponding representatives that vanish in $L^2$ have a finite basis, so discard the null sets for just these relations. If the right kernel had dimension at least two, evaluation of $(BW_b)_j$ at any remaining point would be a real linear functional with a nonzero vector in its kernel. Applying (1) to that vector gives $(d_b)_j=0$ there. Repeat for each site and parity. This forces $d=0$, excluded by free uniqueness. Index zero gives the adjoint dimension, and (1) fixes the multiplier scale.
```

**2026-12-17T07:31:24.217Z**

```
The transformed equations hold across zero. Cut out a radius-$\epsilon$ disk. The derivative of the cutoff has $L^{4/3}$ norm $O(\epsilon^{1/2})$, so its pairing against a locally bounded test function times $\widetilde U$ tends to zero. The source lies in $L^{4/3}$. Applying the bootstrap to (3) gives bounded transformed fields, hence $|U(Z)|=O(|Z|^{-1})$ at infinity. To bound derivatives on a fixed annulus, the rescaling $U_R(Z)=R U(RZ)$, $R\ge1$, is uniformly bounded there, and solves the original local cubic system with prefactor $R^{-1}$. Interior $W^{1,p}$ estimates for $p>2$ followed by iteration on smaller annuli give uniform bounds on each derivative on the unit circle. Rescale back and apply the product identity to obtain (2).
```

**2026-12-17T07:32:10.072Z**

```
## Finite-dimensional reduction

Write $h=x+y$ in $N\oplus N^\perp$. Solve $\nabla_y\Phi(x+y)=0$ locally as $y=Y(x)$ by the analytic implicit function theorem and coercivity. The function $f(x)=\Phi(x+Y(x))$ is analytic, nonnegative in a neighborhood of zero and $f(0)=0$. Nearby stationary points correspond precisely to $y=Y(x)$ and $f'(x)=0$. By continuity of the Hessian there is $a>0$ such that
$$
\Phi(x+y)\ge f(x)+a\|y-Y(x)\|_2^2
$$
on a sufficiently small neighborhood.
```

**2026-12-17T07:32:55.352Z**

```
sed -i 's/e.b<\\.0015/e.b<.00015/; s/q.b<10.63/q.b<10.6215/' "$D/materials/enclose.cpp"
```

**2026-12-17T07:33:00.162Z**

```
PYTHON=$B sh ../materials/replay.sh > ../materials/replay.txt; cat ../materials/replay.txt
```

**2026-12-17T07:33:49.186Z**

```
cat "$D/materials/replay.txt"
```

**2026-12-17T07:33:49.341Z**

```
boxes 30545, enclosure [10.621420983301183,10.621483546765729], exact endpoints [0x1.53e2ae420a74bp+3,0x1.53e331768b8c7p+3]
164 10.62145230805628 1.7763568394002505e-15
320 10.621452275287588 2.4424906541753444e-15
640 10.621452272995974 2.220446049250313e-15
```
