# A mixed-phase upper bound

Use the plane problem in [structure.md](structure.md) in slow then fast order. The two controls can be eliminated pointwise. For each parity let $u$ denote the corresponding part of $W$, $g$ the same part of $DW$. If $u\ne0$ the minimum of $|d_b|^2$ subject to $P(d_b)u=g$ is
$$
2p^2+6q^2,\qquad
p=\frac{u\cdot g}{|u|^2},\quad
q=\frac{(-u_2,u_1)\cdot g}{|u|^2}.
$$
Indeed, for $A=B^t\operatorname{diag}(Bu)$ the least-norm solution is $A^t(AA^t)^{-1}g$. In the frame along and perpendicular to $u$, the row Gram matrix has eigenvalues $|u|^2/2,|u|^2/6$. For a unit $a$ in the column plane, $\sum_i a_i^4=1/2$ by squaring $\sum_{i<j}a_i a_j=-1/2$ and using $\sum_i a_i=0$. Differentiating along the unit circle gives zero cross term. The second eigenvalue follows by the row norms squared $2/3$ of $B$. Set the control to zero where $u=g=0$.

## Fixed profile

Use physical coordinates $(t,Z)$ with $x=t$, $y=Z/c_1$, $b=c_2/c_1$, $r=(1+x^2+y^2)^{-1}$, $X=x^2r$, $Y=y^2r$. In this note $X$ is a bounded coordinate. The rows of [profile.txt](profile.txt) give $A,B_0,H,K$, respectively. Interpret each as a degree-five Bernstein polynomial
$$
\sum_{j=0}^5\sum_{k=0}^{5-j} a_{jk}
\binom5j\binom{5-j}k X^j Y^k r^{5-j-k},
$$
with columns in the displayed nested-loop order. Coefficients are the exact terminating decimals. Take
$$
F=1+r A,\qquad V=1+r B_0,\qquad
W=(x r F-i y r V,\ rH+i x y r^2 K).
$$
The spatially varying imaginary part of the second channel is essential to this search family. Positivity and partition of unity of the Bernstein basis give $F,V>0.04$, $H>0.05$. The field belongs to $L^4$ and is nonzero.

Let $\mathcal X=\partial_X-X\partial_X-Y\partial_Y-r\partial_r$ and $\mathcal Y=\partial_Y-X\partial_X-Y\partial_Y-r\partial_r$ act on homogeneous polynomials before restriction to the simplex. Then $\partial_x A=2xr\mathcal X A$ and $\partial_y A=2yr\mathcal Y A$, and similarly for the other polynomials. Define
$$
\begin{aligned}
G&=2+A+B_0+2X(\mathcal X A-2A)+2Y(\mathcal Y B_0-2B_0),\\
L&=2(\mathcal Y A-2A-\mathcal X B_0+2B_0),\\
J_2&=2(\mathcal X H-H)-b[K+2Y(\mathcal Y K-2K)],\\
N&=K+2X(\mathcal X K-2K)+2b(\mathcal Y H-H).
\end{aligned}
$$
Differentiation gives $\Re DW=r^2(G,xJ_2)$ and $\Im DW=y r^2(xr L,N)$. In particular the derivative of the leading Cauchy tail cancels, and both imaginary fields vanish on $y=0$. The ratio $|g|/|u|$ is bounded by a constant times $r$ for each parity off this line. Thus both controls are in $L^2$ on the entire plane, including the tails.

## Compact integral

Write
$$
d=XF^2+rH^2,\quad e=V^2+XrK^2,\qquad
P=\frac{FG+HJ_2}{d},\quad Q=\frac{XFJ_2-rHG}{d},\quad
T=\frac{-VL+KN}{e},\quad S=\frac{-VN-XrKL}{e}.
$$
The two pairs $(p,q)$ above are $(xr^2P,rQ)$ and $(xr^2T,rS)$. The cost is invariant under either axis reflection. Put $u=\tan(\theta/2)$ for the polar angle in the first quadrant, so
$$
X=(1-r)\left(\frac{1-u^2}{1+u^2}\right)^2,\qquad
Y=(1-r)\left(\frac{2u}{1+u^2}\right)^2.
$$
Summing quadrants and including the action factor gives
$$
\int_0^1\int_0^1\frac{c_1}{1+u^2}
\big[2Xr(P^2+T^2)+6(Q^2+S^2)\big]\,dr\,du.
$$
The only limiting denominator issue is $X=r=0$. An almost-everywhere majorant for the even part in square brackets is $6[(G/H)^2+(J_2/F)^2]$ by $2p^2+6q^2\le6|g|^2/|u|^2$ in the original parity notation.

## Enclosure

The C++ program reads exact integer numerators over $10^7$. The three degree-four Bernstein contractions per row are the averages of the control points shifted in the $r,X,Y$ directions, respectively. Multiplying by $r,X,Y$ and summing reconstructs the original polynomial. The last two contractions times five give the ambient $\partial_X,\partial_Y$, and subtracting five times the polynomial gives $\mathcal X,\mathcal Y$ by homogeneity.

The enclosure uses the earlier [plane witness’s interval method](../rigor.md). Every binary64 endpoint operation expands by one nextafter. Use round-to-nearest IEEE binary64, gradual underflow, correctly rounded square root, no reassociation, no excess precision and no fused contraction. Each dyadic square has exactly representable endpoints. Arrays of five intervals enclose the normalized derivatives through order four in one variable by power-series product and division. On a square of side $w$, tensor two-node Gauss quadrature for the mean has error bounded by $w^4/180$ times the sum of the two pure fourth Taylor coefficient suprema. In one variable this follows by the Hermite remainder with the two nodes doubled, since the squared monic node polynomial averages to $1/180$ on the unit interval. Positive normalized quadrature weights give the tensor bound. The program subdivides on poor error bounds or nonpositive denominator intervals. At depth 18 any remaining cells use the integrated direct majorant with zero lower bound. The tree is summed with outward rounding. Decimal endpoints for display are supplemented by exact hexadecimal values in [replay.txt](replay.txt).

The independent numerical check works directly in Cartesian coordinates compactified by tangent maps. It differentiates four real components by complex steps, obtains the two velocities and frame by diagonalizing the compressed three-site matrix, solves the $2\times2$ row Gram equations and integrates the six reconstructed site control squares. Its residuals and quadrature changes are diagnostics. The verified bound comes from the interval program.
