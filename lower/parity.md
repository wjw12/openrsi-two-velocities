# The two parity fields must differ at low cost

Use the [plane equation and action](lower.md) and let $J_{\rm same}$ denote the infimum under the extra restriction $d_e=d_o$. We prove
$$
J_{\rm same}\ge12.17.
$$
In fact every admissible pair with $\mathcal A\le11.54$ satisfies
$$
\|d_e-d_o\|_{L^2(\mathbb R^2;\mathbb R^3)}>0.102\sqrt{2}.
$$
At $\mathcal A\le10.63$ the stronger exclusion is
$$
\|d_e-d_o\|_2>0.254\sqrt2.
$$
The independent upper witness of cost at most 10.621484, under its interval-arithmetic assumptions, therefore implies $J_{\rm same}-J\ge1.548516$. The inequalities for individual pairs need no upper witness. They apply to minimizing sequences eventually below 10.63 without assuming an extremizer exists. This does not decide whether the optimal plane threshold controls the original lattice problem.

## Reduction to an intensity in each channel

Write $d_+=(d_e+d_o)/2$, $d_-=(d_e-d_o)/2$ and
$$
P(d_+)=h I+\begin{pmatrix}a&r\\r&-a\end{pmatrix},\quad
P(d_-)=K,\quad
x=\|h\|_2^2,\quad y=\|a\|_2^2,\quad
\varepsilon=\|d_-\|_2/\sqrt2.
$$
The original forcing is $P(d_+)W+K\bar W$. By the site Gram matrix of [Section 4](lower.md#4-reducing-the-two-diagonal-costs),
$$
\mathcal A=\tfrac32 x+3y+3\|r\|_2^2+\varepsilon^2,\qquad
\|K\|_{\rm op}\le |d_-|/\sqrt2,\qquad
|K_{12}|\le |d_-|/\sqrt6.
$$
The middle inequality uses the fourth-power identity on unit vectors in the column plane.

Recall the decreasing function
$$
 F_j(s)=\sup_{T>0}\left(4\pi c_j\frac{2T}{\sinh(2T)}-\frac{s}{\sinh^2 T}\right),\qquad F_j(0)=4\pi c_j .
$$
Use [equation (2)](lower.md#2-a-weighted-inverse-estimate-with-arbitrary-diagonal-term) in the following form. If $(D_j-\alpha)u=f$, $\alpha\in L^2$, $u\in L^4$, $b\ge0$ in $L^2$ and $f=\sqrt b\,v$ with $v\in L^2$, then
$$
 F_j(\|\alpha\|_2^2)\int b|u|^2\le \|b\|_2^2\int |v|^2 .
\tag{10}
$$
This holds for every choice of b. Use the same b for the two speeds so that the two inequalities can be added **before** bounding their right sides.

## Removing the scalar term at the slow speed

As in [Section 3](lower.md#3-applying-both-speeds), multiply each component by $e^{-\psi-i\chi_j}$ using smooth compactly supported real functions. With $U=\operatorname{diag}(e^{-i\chi_j})$ the traceless matrix above changes by unitary conjugation, and $K$ becomes $UKU^t$ acting on the conjugate vector. All operator norms and off-diagonal entry moduli are preserved. The new scalar terms are $H_j=h-D_j(\psi+i\chi_j)$.

There is a sequence of these changes with $H_1\to0$ and $H_2\to H$ in $L^2$, where
$$
 \|H\|_2^2\le0.48 x,\qquad
 \|\Re H\|_2\le0.336\sqrt{x}.
\tag{11}
$$
Indeed at frequencies $(\xi,\eta)$ set $k_j=(\xi,c_j\eta)$ and $\lambda_j=|k_j|^2$. Regard each complex function as a real pair before Fourier transformation. The real change has symbol $i k_j\widehat\psi$ and the imaginary one uses $i k_j^\perp\widehat\chi_j$. Choose the latter to remove the perpendicular component of $(\widehat h,0)$ in each channel. Take $\widehat\psi=-i\xi\widehat h/\lambda_1$, leaving
$$
 \widehat H=k_2\xi(1/\lambda_2-1/\lambda_1)\widehat h .
$$
These prescriptions give square-integrable gradients. For smooth compactly supported changes approximating them, first truncate frequencies to annuli away from zero and infinity. The resulting real potentials belong to $H^1$ and may be approximated there by real compactly supported smooth functions. Then exhaust the nonzero frequencies. No limiting exponential multiplier is needed.

To check (11), put $g=(c_2/c_1)^2<4.04$ and $u=c_1^2\eta^2/\xi^2$ for $\xi\ne0$. The multiplier modulus on the real component is
$$
 (g-1)u/[(1+u)(1+gu)]\le(\sqrt g-1)/(\sqrt g+1)<0.336.
$$
The full squared modulus is
$$
 \frac{(g-1)^2 u^2}{(1+u)^2(1+gu)} .
$$
It increases with g. For $G=4.04$, dividing the denominator by $u^2$ and using the tangent $u^{-2}\ge 4/3-(16/27)u$ at $3/2$ gives a lower bound
$$
1+2G+4/3+2\sqrt{(2+G)(G-16/27)}>(G-1)^2/0.48.
$$
The cases $u=0$ or $\xi=0$ follow directly. In particular for $s\ge0$ we have
$$
\|H-sa\|_2^2\le L(s)=s^2y+0.48x+0.672s\sqrt{xy},
\tag{12}
$$
since a is real. A weaker estimate used in the first verification is $L(s)=(s\sqrt y+\sqrt{x/2})^2$.

## Necessary constraints for a low-cost pair

Suppose $\mathcal A\le A_0$ and $\varepsilon\le e$. Put $S=A_0/3-x/2$, so $0\le y\le S$ and $\|r\|_2^2\le S-y$. The following quantities are lower bounds for the two scalar functions after removing the entire diagonal and keeping the off-diagonal entries as forcing:
$$
 E=F_1((\sqrt y+e)^2),\qquad
 G=F_2((\sqrt{L(1)}+e)^2).
$$
Indeed one can absorb the diagonal conjugate terms into complex scalar coefficients by replacing $K'_{jj}\bar W_j$ by $K'_{jj}(\bar W_j/W_j)W_j$ in transformed coordinates, with ratio zero at zeros. Each coefficient changes by at most $\|K\|_{\rm op}$ pointwise. The remaining forcing for speed j has modulus at most $q |W_{3-j}|$, $q=|r|+|K_{12}|$. Apply (10) to weight $b=q$ for each j and multiply. Both weighted component integrals are positive by scalar uniqueness, since a vanishing weighted component forces the other scalar equation to be homogeneous. The limiting bound is
$$
 EG\le(\sqrt{S-y}+0.578 e)^4,
\tag{13}
$$
using $1/\sqrt3<0.578$.

Now fix a split parameter $0<t\le1$. For this paragraph t denotes the split only. Use
$$
 b=\sqrt{t^2 a^2+r^2}+\|K\|_{\rm op},\qquad
 R=\left(\sqrt{S-(1-t^2)y}+e\right)^2\ge\|b\|_2^2 .
$$
Retain the diagonal coefficients $H_1+(1-t)a$ and $H_2-(1-t)a$ on the left of the transformed equations. The remaining two-component forcing is bounded in length by $b|W|$. This uses the exact norm $\sqrt{t^2a^2+r^2}$ of the traceless matrix with diagonal entries $\pm t a$, preserved after the change of phases. It includes the full conjugate term in the bound. Add (10) at both speeds with $v_j$ the corresponding forcing divided by $\sqrt b$, zero where b vanishes. Normalize the two intensities $\int b|W_j|^2$ by their sum. The sum is positive, since otherwise the remaining forcing vanishes identically and uniqueness gives zero in both channels.

On the **same** normalized intensities, apply (10) again with the full diagonal on the left. The resulting right side for each j is bounded using $q\le b$. Thus some $p\in[0,1]$, the limiting first intensity fraction, must satisfy
$$
 Bp+C(1-p)\le R,\quad
 Ep\le R(1-p),\quad G(1-p)\le Rp,
\qquad B=F_1((1-t)^2 y),\quad C=F_2(L(1-t)).
\tag{14}
$$
To justify the limits in (13)–(14), apply the inequalities after each smooth change, replace diagonal norms by their upper bounds from the triangle inequality, and extract a subsequence of intensity fractions in $[0,1]$. The norm upper bounds converge by (11)–(12), or can be taken with vanishing positive slack. Each fixed positive trial T in (10) gives an affine lower bound, so taking such limits and then suprema is legitimate. The choice of p may depend on t.

## Verification

Use [parity.py](parity.py) with [floor.py](floor.py) alongside it. Run standard Python 3 with assertions enabled. The proof uses rational arithmetic and outward rounding by integer square root. Every nonnegative argument v sent to upper_root() is bounded above after square root by $(1+\lfloor 10^8\sqrt v\rfloor)/10^8$, with zero preserved. The lower bounds on $F_j$ are maxima of zero and the same 896 lower affine estimates used by [the scalar check](lower.md#5-a-rational-two-variable-check). For the slow speed at zero use the explicit formula.

The code covers all $x,y\ge0$ with $x/2+y\le A_0/3$ by a rectangle. On each box use the smallest x in S, smallest y in $S-y$ and $S-(1-t^2)y$, and largest x and y in all arguments of $F_j$. These choices enlarge the feasible set. After testing (13), eliminate p from (14). Necessarily $R\ge\min(B,C)$. When $B\le R<C$, one needs
$$
 R(R-B)\ge E(C-R),
$$
by combining the first two inequalities. For $C\le R<B$ exchange $B,C$ and replace E by G. Each failed test excludes the entire box. Otherwise the code subdivides and reports an error at a fixed depth if unresolved.

The [verification](parity.txt) first repeats the weaker check with $t=1$, then uses (12) with $t\in\{1,5/6,3/4,9/10\}$. It excludes all boxes for $(A_0,e)=(12.17,0)$, $(11.54,0.051)$ and $(10.63,0.127)$. Thus $J_{\rm same}\ge12.17$. Multiplying each excluded mismatch threshold by $2\sqrt2$ gives the claimed bounds on $\|d_e-d_o\|_2$.
