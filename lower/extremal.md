# The scalar weighted estimate is sharp

Here $D=\partial_t+ic\partial_X$, $c>0$, and $R_a=(D-a)^{-1}$ as in [the inverse estimate](lower.md#2-a-weighted-inverse-estimate-with-arbitrary-diagonal-term). Fix any $T>0$, put $b=\sinh^2 T$ and use $z=t+iX/c$, $r=|z|$. The following smooth potentials and fields on the plane give equality in (2):
$$
H=(1+r^2)^2+4br^2,\quad
a=-4bz/H,\quad q=2(1+r^2)/H,
\qquad u=H^{-1/2},\quad v=-z H^{-1/2}.
$$
The control $a$ is complex. Both $a$ and $q$ are in $L^2$, and $u,v\in L^4$. Direct differentiation gives
$$
D u=a u+qv,\qquad D\bar v=-a\bar v-q\bar u.
$$
Thus for $S=\sqrt q R_a\sqrt q$ we have $S(\sqrt q v)=\sqrt q u$ and $S^*(\sqrt q u)=\sqrt q v$. These are nonzero $L^2$ vectors and give $\|S\|\ge1$.

For $w_s=(e^{s/2}u,e^{-s/2}\bar v)$ the determinant quotient in (1) equals $4/(e^s+e^{-s}r^2)^2$, of integral $4\pi c$ for every $s$. The determinant terms have the same phase because $a u\bar v\ge0$. The final Cauchy–Schwarz step in averaging over $s\in[-T,T]$ is exact since $|a|/q=\sinh^2 T/\cosh(\log r)$. Consequently
$$
4\pi c=\frac{\coth T}{T}\|a\|_2^2+\frac{\sinh(2T)}{2T}\|q\|_2^2 .
$$
This calculation uses only direct integrals of the functions above, so compact support is unnecessary. Applying (2) yields $\|S\|\le1$ and proves equality.

The quantity $\|a\|_2^2$ increases continuously from zero to infinity as $T$ runs from zero to infinity. This follows by monotonicity of $4br/H$, domination on bounded parameter intervals and its limiting profile $1/r$. At $T=0$ take limits with $a=0$. Thus for any fixed $x\ge0$ the one-speed envelope
$$
\sup_{s>0}\left[4\pi c\frac{2s}{\sinh(2s)}-\frac{x}{\sinh^2 s}\right]
$$
is exactly the infimum of $\|q\|_2^2/\|\sqrt q R_a\sqrt q\|^2$ over $\|a\|_2^2=x$ and nonzero nonnegative $q\in L^2$. This does not address simultaneous equality in the two real parity equations. Any improvement for that problem needs information beyond the two scalar norms alone.
