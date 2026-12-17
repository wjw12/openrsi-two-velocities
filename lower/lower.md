# A plane lower bound using scalar resolvents and a common change of amplitude

Set $c_1=(13-\sqrt{19})/30$, $c_2=(13+\sqrt{19})/30$, $D_j=\partial_t+i c_j\partial_X$, and let the columns of $B$ be any real orthonormal basis of $(1,1,1)^\perp$ in three dimensions. Put $P(d)=B^t\operatorname{diag}(d)B$. Consider all pairs of real $L^2(\mathbb R^2;\mathbb R^3)$ controls $d_e,d_o$ admitting a nonzero $W\in L^4(\mathbb R^2;\mathbb C^2)$ with
$$
\operatorname{diag}(D_1,D_2)W=P(d_e)\Re W+iP(d_o)\Im W
$$
in distributions.

**Claim.** Their action $\mathcal A=\frac14\int (|d_e|^2+|d_o|^2)$ is at least $2119/500=4.238$. Thus the same is true of the infimum $J$. The final two-variable inequality is checked by [exact rational arithmetic](floor.py). Only a nonsharp mapping bound for the Cauchy kernel is needed. No symmetry, decay rate or smoothness of these controls is assumed.

The main steps are to move the inter-component couplings into a single positive weight, treat each speed separately by doubling a singular vector, and reduce both diagonal costs by the same change of amplitude.

## 1. Integrated curvature for a single speed

Let $D=\partial_t+ic\partial_X$ with $c>0$. Suppose $w$ is a smooth nonzero complex two-vector on the plane in the sense of being nonzero somewhere, $w\in L^4$, $Dw$ has compact support and $|Dw|\le M |w|$ for a bounded function $M$. Then
$$
4\pi c\le \int_{w\ne0} \frac{|\det(w,Dw)|^2}{|w|^4}.
\tag{1}
$$
First set $x=t,y=X/c$ so $D=\partial_x+i\partial_y$ and the area factor is $c$.

We justify the behavior at infinity. In the exterior, $w$ is holomorphic in $z=x+iy$. If it vanishes throughout the exterior it vanishes everywhere. Indeed write $Dw=G w$ with $G=(Dw)w^*/|w|^2$ where defined and zero at zeros. This is a bounded measurable matrix. On a sufficiently small disk $E$ solve
$$
U=I+K(1_E G U),\qquad K f=\frac1{2\pi z}*f
$$
by contraction on bounded matrices. The integral of the absolute kernel over a translated radius-$r$ disk is at most a constant times $r$, so $U$ is uniformly close to $I$. It belongs locally to $W^{1,2}$ by the $L^2$ derivative multipliers for $K$. Consequently $U^{-1}w$ is distributionally holomorphic on the disk by the product and chain rules. If $w$ vanishes on an open subset, holomorphic uniqueness extends the vanishing to the disk. Overlapping disks give the assertion.

Holomorphicity and $L^4$ integrability imply decay at infinity by averaging on disks of radius $|z|/2$. Thus $w=z^{-k}(b+O(1/z))$ there, with integer $k\ge1$ and $b\ne0$. For $u=(w,\varepsilon)$, $\varepsilon>0$ constant, put
$$
f=\log |u|,\quad \eta_j=\Im(u^*u_j)/|u|^2,\quad
Q=u^*Du/|u|^2,\quad \Pi=I-uu^*/|u|^2.
$$
Here $u_j$ denotes differentiation in $x$ or $y$. Differentiation gives
$$
\begin{aligned}
\nabla f&=(\Re Q+\eta_y,\Im Q-\eta_x),\\
\Delta f-\operatorname{div}(\Re Q,\Im Q)
 &=\partial_x\eta_y-\partial_y\eta_x
 =2\Im[(\Pi u_x)^*\Pi u_y]/|u|^2
 \ge -\tfrac12|\Pi Du|^2/|u|^2 .
\end{aligned}
$$
The last inequality is $|\Pi u_x-i\Pi u_y|^2\ge0$ after rearrangement. Integrate over a large disk with $Dw=0$ and $w\ne0$ along its boundary. First send $\varepsilon$ to zero. The integrand $|\Pi Du|^2/|u|^2$ is bounded by $M^2$ and vanishes outside a compact set. It goes to zero at zeros and to $|\det(w,Dw)|^2/|w|^4$ elsewhere. The outward flux of $\nabla\log|w|$ tends to $-2\pi k$ as the radius tends to infinity. This proves (1).

## 2. A weighted inverse estimate with arbitrary diagonal term

For a complex $a\in L^2$ let $R_a=(D-a)^{-1}$ from $L^{4/3}$ to $L^4$. For a nonnegative $q\in L^2$ put $N=\|\sqrt q R_a\sqrt q\|_{2\to2}$. We prove existence and uniqueness of the inverse and the estimate, for every $T>0$,
$$
\left(4\pi c-\frac{\coth T}{T}\|a\|_2^2\right)N^2
\le \frac{\sinh(2T)}{2T}\|q\|_2^2 .
\tag{2}
$$

Begin with smooth compactly supported $a,q$. The Cauchy inverse $K_c$ of $D$ is $K$ of Section 1 in the rescaled coordinates. It is bounded $L^{4/3}\to L^4$ by the Hardy–Littlewood–Sobolev inequality applied to the absolute kernel. Free $L^4$ solutions are zero by holomorphicity and averaging. Since $h=K_c a$ is smooth and bounded, $R_a f=e^h K_c(e^{-h} f)$ is the unique inverse in these spaces.

The weighted inverse on $L^2$ is compact. Its kernel has bounded support and is bounded in modulus by a constant times inverse distance. Truncate at distance $\delta$ to get a Hilbert–Schmidt kernel. The omitted part has operator norm $O(\delta)$ by the Schur test. For $N>0$, take unit right and left singular vectors attaining the norm and define $u,v$ by applying $R_a\sqrt q$ to the right vector and $R_a^*\sqrt q$ to the left one. Then $u,v\in L^4$ and
$$
D u=a u+q v/N,\qquad D\bar v=-a\bar v-q\bar u/N .
$$
Here $D^*=-\overline D$. The singular-vector equations give $\sqrt q u$ and $\sqrt q v$ equal to $N$ times the left and right vectors, respectively. The equations imply smoothness by local elliptic regularity, or by iterating the localized $L^2$ first-derivative estimate from the Fourier symbol of $D$.

Apply (1) to $w_s=(e^{s/2}u,e^{-s/2}\bar v)$ for each real $s$. Its determinant is
$$
\det(w_s,Dw_s)=-2a u\bar v-(q/N)(|u|^2+|v|^2).
$$
Where $uv\ne0$, set $b=\log(|u|/|v|)$. The integrand of (1) is bounded above by
$$
\frac{(|a|+(q/N)\cosh b)^2}{\cosh^2(b+s)}.
$$
At a zero of one component use the limiting formula, at a joint zero take zero. Average over $s\in[-T,T]$. The average of $1/\cosh^2(b+s)$ is
$$
\frac{\sinh(2T)}{2T(\sinh^2 T+\cosh^2 b)}.
$$
Cauchy–Schwarz on the two numerator terms thus bounds the averaged integrand by
$$
\frac{\sinh(2T)}{2T}\left(\frac{|a|^2}{\sinh^2 T}+\frac{q^2}{N^2}\right).
$$
This proves (2), trivial also for $N=0$.

For fixed smooth $a$ the estimate extends to $q\ge0$ in $L^2$ by approximation, using continuity of $q\mapsto \sqrt q$ into $L^4$. If $\|a\|_2\le R$, choose $T$ large depending only on $c,R$ so the parenthesis on the left of (2) is positive and bounded away from zero. This gives $N\le C(c,R)\|q\|_2$. For arbitrary $f,g$ of unit $L^{4/3}$ norm take $q=|f|^{2/3}+|g|^{2/3}$. Now $\|q\|_2\le2$ and $f/\sqrt q$, $g/\sqrt q$ both have $L^2$ norm at most one, taking zero at common zeros. Hence $|\langle g,R_a f\rangle|\le2C(c,R)$ uniformly in smooth $a$ in that ball.

Finally approximate any $a\in L^2$ by smooth compactly supported $a_n$. The inverse identity
$$
R_{a_n}-R_{a_m}=R_{a_n}(a_n-a_m)R_{a_m}
$$
and the uniform bound give an operator-norm limit solving the equation distributionally. Any solution of $(D-a)u=0$ in $L^4$ satisfies $u=R_{a_n}((a-a_n)u)$, hence vanishes. This proves the asserted inverse and extends (2) by taking limits.

## 3. Applying both speeds

Write $p_{bj}=P(d_b)_{jj}$ and $r_b=P(d_b)_{12}$ for $b=e,o$. Define $q=\sqrt{r_e^2+r_o^2}$. For each $j$ write $W_j=|W_j|e^{i\theta_j}$ with any measurable phase at its zeros. Then
$$
D_j W_j=a_j W_j+f_j,\qquad
a_j=p_{ej}\cos\theta_j e^{-i\theta_j}+i p_{oj}\sin\theta_j e^{-i\theta_j},
\qquad |f_j|\le q |W_{3-j}|.
$$
For **any** smooth compactly supported real $\psi,\chi_1,\chi_2$, replace $W_j$ by
$e^{-\psi-i\chi_j}W_j$ and $a_j$ by $a'_j=a_j-D_j(\psi+i\chi_j)$. The off-diagonal inequality remains true for the transformed equation, because both components were multiplied by the same modulus.

Put $X_1=\|a'_1\|_2^2$, $X_2=\|a'_2\|_2^2$. Apply Section 2 with these diagonal terms and the common $q$, obtaining norms $N_j$. In the transformed variables
$$
\|\sqrt q W_j\|_2\le N_j\|f_j/\sqrt q\|_2
\le N_j\|\sqrt q W_{3-j}\|_2 .
$$
Neither weighted norm can vanish, since if one vanishes both do, both forcing terms vanish, and both scalar equations have only zero homogeneous solutions. Hence $N_1 N_2\ge1$. By (2),
$$
\|q\|_2^2\ge\sqrt{F_1(X_1)F_2(X_2)},\qquad
F_j(x)=\sup_{T>0}\left(4\pi c_j\frac{2T}{\sinh(2T)}-\frac{x}{\sinh^2 T}\right).
\tag{3}
$$
Each supremum is nonnegative by the limit at infinity. The inequality holds also at limits of the transformed squared norms, by taking limits for each pair of positive $T$ values first.

## 4. Reducing the two diagonal costs

Decompose the original action as
$$
\mathcal A=J_d+\tfrac32\|q\|_2^2.
$$
Here $J_d$ is one quarter of the squared norm of the two controls projected onto the span of the two site vectors $b_1^2,b_2^2$, where $b_j$ is column $j$ of $B$ and products are componentwise. Indeed these site vectors have squared norms $1/2$, inner product $1/6$, and are both orthogonal to $b_1 b_2$, whose squared norm is $1/6$. For any unit $z$ in the column plane, $\sum_i z_i^4=1/2$ follows by squaring $\sum_{i<j}z_i z_j=-1/2$ and using $\sum z_i=0$. Expanding the fourth-power identity on $b_1\cos\theta+b_2\sin\theta$ gives the inner products. The component along $b_1 b_2$ therefore costs exactly $6r_b^2/4$ at each parity.

We show that **some limiting choice** of the changes of Section 3 satisfies
$$
\frac{X_1}{s_1}+\frac{X_2}{s_2}\le J_d,\qquad s_1=1.174,\quad s_2=2.838.
\tag{4}
$$
All decimals used in inequalities are exact. Identify complex functions with real two-vectors. In the real Hilbert space with squared norm on the left, take the distance from $(a_1,a_2)$ to the closed linear span of $(D_j(\psi+i\chi_j))_{j=1,2}$. Approximating the projection gives a sequence of the allowed smooth changes and convergence in both components. For the distance estimate it suffices by orthogonal projection to bound every annihilating real pairing:
$$
\left|\int (z_1\cdot a_1-z_2\cdot a_2)\right|^2
\le J_d\int(s_1 |z_1|^2+s_2 |z_2|^2).
\tag{5}
$$
Here $z_j$ are any real $L^2$ two-vectors for which the pairing is zero on all changes.

Write $z_j=(u_j,v_j)$ and $l_j=u_j\cos(2\theta_j)-v_j\sin(2\theta_j)$. The coefficients of $p_{ej},p_{oj}$ in $z_j\cdot a_j$ are $(u_j+l_j)/2,(u_j-l_j)/2$. Apply Cauchy–Schwarz in the projected site variables, including both parities and integration. Using the inner products just computed bounds the left side of (5) by $J_d$ times the integral of
$$
u_1^2+u_2^2-\tfrac23 u_1 u_2 + l_1^2+l_2^2-\tfrac23 l_1 l_2.
$$
Since $|l_j|\le |z_j|$, the last three terms are at most
$(1+\tau/3)|z_1|^2+(1+1/(3\tau))|z_2|^2$, taking $\tau=5/6$.

It remains to exploit the annihilation property. At frequencies $(\xi,\eta)$ dual to $(t,X)$, put $\lambda_j=\xi^2+c_j^2\eta^2$. Testing against the independent imaginary changes forces $\widehat z_j$ parallel to $(\xi,c_j\eta)$ almost everywhere. Testing against the common real change then gives
$$
\widehat z_j=(\xi,c_j\eta) H/\lambda_j
$$
for a common complex scalar $H$ off frequency zero. Thus by Plancherel it is enough to prove
$$
x^2+y^2-\tfrac23 xy\le(\tfrac23-\delta)x+(\tfrac23+\delta)y,
\quad x=\xi^2/\lambda_1,\quad y=\xi^2/\lambda_2,\quad \delta=0.7705.
\tag{6}
$$
Indeed for $\xi\ne0$ this becomes the remaining quadratic estimate after multiplication by $|H|^2/\xi^2$, since $1+\tau/3+2/3-\delta\le s_1$ and $1+1/(3\tau)+2/3+\delta\le s_2$. When $x=y$ the inequality follows directly. Otherwise put $a=(c_2/c_1)^2$, $r=x/y$. The largest permitted $\delta$ at this frequency is
$$
\frac{2[x(1-x)+y(1-y)]-(x-y)^2}{3(x-y)}
=\frac{r+a/r-(a+1)/3}{a-1}
\ge\frac{2\sqrt a-(a+1)/3}{a-1}
=\frac{131}{39\sqrt{19}}>0.7705.
$$
The equality uses $y=x/(a-(a-1)x)$. This proves (6), (5) and the distance bound (4).

## 5. A rational two-variable check

Use (3) and (4) together at the limiting pair. Write $x=X_1$, $y=X_2$ to get
$$
\mathcal A\ge x/s_1+y/s_2+\tfrac32\sqrt{F_1(x) F_2(y)}.
$$
Outside $[0,8]\times[0,16]$ in the nonnegative quadrant the linear terms suffice. Within that rectangle [floor.py](floor.py) uses only integer and rational operations. Its arctangent formula uses Machin's identity with alternating sums bounding $\pi$ below. The square root of 19 is enclosed by squaring two rational endpoints. For fixed positive $T\le 3.5$ the trial lines in (3) have positive intercept and negative slope. The script rounds the intercept down and the absolute slope up after bounding $\sinh z$ by its positive series through degree 43 and the geometric tail starting at degree 45. The ratio of successive omitted terms is at most $z^2/(46\cdot47)$.

Each box uses one such affine lower bound for each $F_j$. The midpoint rule used to choose a line has no bearing on validity. When the two lines are nonnegative throughout the box, the linear terms plus the geometric mean term formed with those lines define a concave function. Indeed the geometric mean of nonnegative arguments is the infimum of their positively weighted arithmetic means with reciprocal weights. A lower bound at every corner therefore applies throughout the box. The corner comparisons use exact squaring only when the missing amount is nonnegative. Otherwise the linear terms already suffice. Failed checks subdivide or raise an error. Run with standard Python 3 and assertions enabled.

~~~sh
python floor.py
~~~

The [recorded run](floor.txt) used 185 boxes to depth 8. This proves the stated lower bound. The argument does not prove sharpness of the weighted scalar estimate for the two velocities simultaneously, compatibility of equality in the diagonal and off-diagonal estimates, or optimality of any specific control.
