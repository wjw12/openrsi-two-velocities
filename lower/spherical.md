# Keeping the real parity directions

For the [same distributional problem](lower.md) we obtain the stronger unconditional bound
$$
\boxed{J\ge 4.59.}
$$
We keep the real and imaginary parts distinct in a real-linear inverse problem. The orientation of two contributions to its determinant constrains the maximum possible forcing on each point of the sphere. This calculation uses the regularity and inverse facts proved in Sections 1–2 of [the scalar argument](lower.md) but does not use its numerical bound.

## Weighted version of the plane integral

Take the smooth spinor $w$ of Section 1 there. Put $z=t+iX/c$. Away from zeros set
$$
n(w)=(X_s,Y_s,Z_s)=
\frac{(2\Re(w_1\overline{w_2}),\,2\Im(w_1\overline{w_2}),\,|w_1|^2-|w_2|^2)}{|w|^2}
\in \mathbb S^2.
$$
Use $d\omega$ for ordinary sphere area of total mass $4\pi$. For every continuous nonnegative function $g$ on the sphere,
$$
 c\int_{\mathbb S^2}g\,d\omega
 \le \int_{w\ne0}g(n(w))\frac{|\det(w,Dw)|^2}{|w|^4}\,dt\,dX.
\tag{7}
$$

Here are details concerning zeros and degree. In coordinates $x=t,y=X/c$ put $\eta=\Im(w^*dw)/|w|^2$ on the nonzero set. Then $2d\eta$ is the pullback by $n$ of sphere area with a suitable fixed choice of orientation. For example in the chart $\zeta=w_2/w_1$, $\eta=d\arg w_1+\Im(\bar\zeta\,d\zeta)/(1+|\zeta|^2)$ and $2d\eta=4\,d\Re\zeta\wedge d\Im\zeta/(1+|\zeta|^2)^2$. This chart sets our orientation. The sign of the second ambient coordinate in $n$ has no effect on unsigned sphere averages. Pointwise,
$$
 \frac{|\det(w,Dw)|^2}{|w|^4}\,dx\,dy \ \ge\ -2d\eta
$$
by the square inequality in Section 1 with no regularizer.

The local factorization $w=U H$ there uses a holomorphic vector $H$ and a continuous invertible matrix $U\in W^{1,2}_{\rm loc}$. Continuity also follows directly from translation continuity in $L^1_{\rm loc}$ of the Cauchy kernel acting on bounded compact sources. Hence common zeros are isolated. There are only finitely many, since near infinity $w=z^{-k}(b+O(1/z))$, $k\ge1$, $b\ne0$. At a zero $p$ write $w=(z-p)^m V$ with $m\ge1$, $V$ continuous, nonvanishing and locally $W^{1,2}$. Thus the sphere map extends continuously and in $W^{1,2}$ over all zeros and smoothly at infinity. The connection there has the local form $m\,d\arg(z-p)+\Im(V^*dV)/|V|^2$ at a finite zero. The latter term has integral tending to zero on a sequence of shrinking circles by square integrability and Cauchy–Schwarz. Otherwise its absolute integral bounded below on all small circles would force a divergent logarithmic integral. At infinity the counterclockwise integral of $\eta$ tends to $-2\pi k$. Stokes on punctured disks gives
$$
 \int 2 d\eta = -4\pi(k+\textstyle\sum_p m_p).
$$
This integrates the ordinary pullback away from zeros. Its coefficients are integrable by the extended map's $W^{1,2}$ regularity. For any smooth $g$ of mean zero on the sphere the two-form $g\,d\omega$ is exact, so the pullback has integral zero. One may use smooth approximations of the extended map converging uniformly and in $W^{1,2}$ by local mollification and nearest-sphere projection, since the pulled-back two-forms then converge in $L^1$. By subtracting the mean and then uniformly approximating continuous $g$, the weighted integral of $2d\eta$ is its unweighted integral times the sphere mean of $g$. The pointwise inequality proves (7).

## Real-linear singular vectors

Keep $p_{bj},r_b,q$ from Section 3 of the scalar argument. For one speed suppress $j$ and write the diagonal potential as
$$
 A u=p_e\Re u+i p_o\Im u=h u+k\bar u,\qquad
 h=(p_e+p_o)/2,\quad k=(p_e-p_o)/2.
$$
Let $\Lambda$ act on the real and imaginary parts of a scalar by the nonnegative diagonal entries $|r_e|,|r_o|$. Thus $\Lambda u=h_r u+k_r\bar u$ with $2(h_r^2+k_r^2)=q^2$. Set $R=(D-A)^{-1}$ in real spaces, and $N=\|\sqrt\Lambda R\sqrt\Lambda\|_{2\to2}$.

For completeness, this inverse exists for arbitrary real $L^2$ diagonal entries. Indeed with the free inverse $K_c$, $K_c A$ is compact on $L^4$. Approximate the entries in $L^2$ by compact smooth functions. For those, the inverse-distance kernel near its diagonal has $O(\varepsilon)$ truncated $L^1$ norm at radius $\varepsilon$, giving small $L^4\to L^4$ error by Young. The far output tail is uniformly small in $L^4$ since the forcing has bounded support and bounded $L^1$ norm on the input unit ball. Smoothly cutting off these regions leaves a compact operator. Any $L^4$ null vector solves $Du=a u$ for a scalar $a=(A u)/u$ where defined, zero elsewhere, and $|a|\le |p_e|+|p_o|$. Section 2 excludes nonzero solutions. Fredholm inversion now gives $R=(I-K_c A)^{-1}K_c$. This construction depends continuously on the two diagonal entries in $L^2$, and $N$ depends continuously also on the entries of $\Lambda$ in $L^2$.

For smooth compact data with $N>0$, take singular vectors just as in Section 2 using real Hilbert spaces. Compactness of the weighted operator follows from compactness of $\sqrt\Lambda K_c\sqrt\Lambda$ by kernel truncation and that of $K_c A$ above, using $R=K_c+K_c A R$. We get smooth functions in $L^4$ satisfying
$$
 D u=h u+k\bar u+\Lambda v/N,
 \qquad D\bar v=-h\bar v-k v-\Lambda\bar u/N .
$$
Both $A$ and $\Lambda$ are symmetric for the real pairing and commute with conjugation. Localized elliptic regularity applies as before. Thus $w=(u,\bar v)$ fulfills the assumptions of (7).

Write $S=|u|^2+|v|^2$, $a=2u\bar v/S$ and $b=(u^2+\bar v^2)/S$ on $S>0$. The determinant becomes
$$
 -\frac{\det(w,Dw)}S=h a+k X_s+(h_r+k_r b)/N.
$$
As vectors in the real plane,
$$
 |a|^2=1-Z_s^2,\qquad |b|^2=1-Y_s^2,\qquad
 \Im(\bar a b)=Z_s Y_s.
$$
The first two equalities and the square of the last one follow by direct expansion. For $m>0$, bound the squared modulus by
$$
 \left[(h^2+k^2)/m+q^2/N^2\right]D_m(n).
$$
To see this, take a real unit direction and bound the squared projection by weighted Cauchy–Schwarz. The contributions of the two terms along the real axis are bounded by $m X_s^2+1/2$. The other two give at most the largest eigenvalue of $m a a^t+b b^t/2$. Its trace is $V=m(1-Z_s^2)+(1-Y_s^2)/2$ and determinant is $mZ_s^2Y_s^2/2$. Thus we may use
$$
 D_m=mX_s^2+\tfrac12+\tfrac12\big[V+\sqrt{V^2-2m Z_s^2Y_s^2}\big].
$$
In particular $1/D_m$ is continuous and positive. Apply (7) with this weight and set
$$
 L(m)=\frac1{4\pi}\int_{\mathbb S^2}D_m^{-1}\,d\omega .
$$
We obtain
$$
 \left[4\pi c L(m)-\frac{\|h\|_2^2+\|k\|_2^2}{m}\right]N^2\le \|q\|_2^2 .
\tag{8}
$$
The estimate holds also for $N=0$. By approximation it holds for the actual rough diagonal and nonnegative weights. Smooth nonnegative compact approximations to the entries suffice.

## Coupling and numerical reduction

Let $x=\|h_1\|_2^2+\|k_1\|_2^2$, $y=\|h_2\|_2^2+\|k_2\|_2^2$. With the sign matrix $E=\operatorname{diag}(\operatorname{sgn} r_e,\operatorname{sgn} r_o)$ the coupling is $\sqrt\Lambda E\sqrt\Lambda$. The two solution equations imply $\|\sqrt\Lambda W_j\|_2\le N_j\|\sqrt\Lambda W_{3-j}\|_2$. As in Section 3 neither norm can vanish. Thus $N_1 N_2\ge1$. Define
$$
 G_j(t)=\sup_{m>0}\max(0,4\pi c_j L(m)-t/m).
$$
Then (8) gives $\|q\|_2^2\ge\sqrt{G_1(x)G_2(y)}$.

The Gram matrix in Section 4 gives the exact diagonal action at one parity,
$\int [9(p_1^2+p_2^2)/16-3p_1p_2/8]$. Summing and applying Cauchy–Schwarz gives
$$
 \mathcal A\ge \tfrac98(x+y)-\tfrac34\sqrt{xy}
                +\tfrac32\sqrt{G_1(x)G_2(y)} .
\tag{9}
$$
The numerical reduction does not assume that the two diagonal fields are aligned.

## Verification of the sphere averages

Run [sphere.py](sphere.py) with [floor.py](floor.py) in the same directory using standard Python 3.9 or newer, with assertions enabled. Only the rational lower bound on $\pi$ is imported.

For a uniform point of the sphere, $z=|Z_s|$ is uniform on $[0,1]$, independent of a quadrant angle $\theta$ uniform on $[0,\pi/2]$, with $Y_s^2=(1-z^2)\sin^2\theta$. Divide each coordinate into $M=112$ equal intervals. In each rectangular cell write $Z=z^2$, $Y=Y_s^2$ and let brackets mean normalized cell average. The following expression follows by expanding $D_m$ and using concavity of square root:
$$
\begin{aligned}
\langle D_m\rangle\le{}&
 \tfrac34+\tfrac32m\langle1-Z\rangle-(m+\tfrac14)\langle Y\rangle\\
 &+\tfrac12\sqrt{m^2\langle(1-Z)^2\rangle+
 \tfrac14\langle(1-Y)^2\rangle+m\langle1-Z-Y-ZY\rangle}.
\end{aligned}
$$
Invert this upper bound to bound $\langle1/D_m\rangle$ below by Jensen.

The code integrates $z^2,z^4$ exactly on each interval. For the angle, midpoint errors for the averages of $\sin^2,\sin^4$ are at most the squared width times $1/12,1/6$, respectively, from second-derivative bounds 2 and 4. Use width at most $11/(7M)$. At the midpoint, replacing $\pi$ by the Machin lower bound costs less than $10^{-14}$ by the first omitted arctangent terms. Replacing sine by the alternating polynomial ending at degree 19 costs at most $(11/7)^{21}/21!<10^{-14}$. The extra rounding allowance $10^{-10}$ covers both errors for both powers. Products of the separate cell averages give the needed bounds on $\langle Y\rangle$, $\langle ZY\rangle$ and $\langle Y^2\rangle$ by independence in the cell.

All five moment bounds use scale $R=10^{10}$. For $m=p/q$ positive rational, the function average() bounds $4qR\langle D_m\rangle$ above using an integer square root rounded up. It rounds the reciprocal mean contribution down at scale R. The rest of the code takes 177 positive rational trial values of $m$ to produce lower affine bounds for $G_j$, with intercept rounded down and absolute slope up. This grid requires no continuum discretization assumption since each trial yields a valid inequality separately.

## Verification over the two costs

Outside $[0,8]^2$, the first two terms of (9) alone give at least $3(x+y)/4>4.59$. On each dyadic box bound $\sqrt{xy}$ above by $(t x+y/t)/2$ with the positive rational $t$ chosen by the script. Choose two affine lower bounds on $G_j$ as in [Section 5](lower.md#5-a-rational-two-variable-check). If they are nonnegative throughout this box the resulting lower function is concave, so a lower bound on its four corners suffices. These comparisons are exact after squaring any positive deficit. Otherwise subdivide, with an error if the prescribed depth is exhausted. The [recorded run](sphere.txt) passed all checks on 125 boxes to depth 7. These steps prove (9) implies $J\ge4.59$.

The inequality loses information when taking the worst real direction in the determinant and when replacing both couplings by their individual singular norms. The proof supplies no matching profile.
