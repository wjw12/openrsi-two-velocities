# Second-round decision

Check the fixed expanded profile independently using rigorous quadrature. Require upper endpoint below 11.54, width below 0.001, agreement with direct quadrature within the enclosure. No optimization in this step. The enclosure targets this profile alone.

## Result and implementation

**Pass.** The action of this single profile is in [11.5386385, 11.5387028]. The upper endpoint is an upper bound on the infimum. The lower endpoint applies only to the profile. The first search's cutoff failure remains recorded.

    g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math enclose.cpp -o enclose
    ./enclose

Use IEEE binary64, round to nearest, gradual underflow, no excess precision or reassociation, correctly rounded square root, and no flush-to-zero or denormals-are-zero. On x86-64 the ordinary SSE2 defaults with these flags work. Each arithmetic endpoint expands outward by one nextafter. Constants are exact signed integers divided using interval arithmetic. No trigonometric library functions enter. See enclosure.txt for exact hexadecimal endpoints of the original run.

## Reduction to a rational integrand

All four quadrants contribute equally. Use $r=1/(1+x^2+y^2)$ and $u=\tan(\theta/2)$ for the polar angle in the first quadrant. Both variables run from zero to one. Let $X=r x^2=(1-r)((1-u^2)/(1+u^2))^2$, $Y=r y^2=(1-r)(2u/(1+u^2))^2$ within the code (X here is a squared radial fraction). The Jacobian after summing quadrants and including the action factor is $c_1/[r^2(1+u^2)]$.

In enclose.cpp the variables F,V,H are the field functions in check.py **divided by r**. G and xK are the real components of the differentiated field **divided by squared r**. For example, writing $h=X-Y$ gives $(x\partial_x+y\partial_y)h=2rh$, yielding G in func(). With $d=XF^2+rH^2$, the squared even coefficients after dividing by $r^2$ are
$$
Xr(FG+HK)^2/d^2,\qquad (XFK-rHG)^2/d^2.
$$
The odd terms follow by cancelling $-y$ before division. The area singularity cancels. At very small cells touching or near $d=0$ use the direct majorant from $2p^2+6q^2\le6|g|^2/|w|^2$. After scaling this gives $6[(G/H)^2+(K/F)^2]$ for the even contribution. This bound only needs to hold almost everywhere. The odd expression remains regular.

## Verified quadrature

Each dyadic square of side w has exactly representable endpoints. The code evaluates the mean by tensor Gauss quadrature with two nodes per axis. For one axis the error in the mean is bounded by $w^4/180$ times the supremum of the absolute fourth Taylor coefficient. Indeed integrate the Hermite remainder at the two nodes with multiplicity two. The average of the squared monic node polynomial on the unit interval is 1/180. Positive normalized weights give the sum of the two one-axis errors for the tensor formula. The arrays in T enclose normalized derivatives through degree four over the full square, using polynomial convolution and coefficient division. Intervals reaching an inadmissible denominator force subdivision. At depth 18 the direct majorant replaces quadrature on remaining cells. Summing outward and checking the enclosure gives the reported result. Independent polar quadrature at 512 nodes returned 11.53867136.
