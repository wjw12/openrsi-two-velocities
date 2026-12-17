# How little fluctuating field can create a two-velocity fermion zero mode?

## Statement

Find a rigorous bracket of width at most 0.10 for the following critical action $J$ on the entire $(t,X)$ plane. Put $c_1=(13-\sqrt{19})/30$, $c_2=(13+\sqrt{19})/30$. Let $B$ be a real $3\times2$ orthonormal frame perpendicular to $(1,1,1)^t$, chosen so $B^t\operatorname{diag}(0.7,0.4,0.2)B=\operatorname{diag}(c_1,c_2)=C$. The column signs do not matter. Write $P(d)=B^t\operatorname{diag}(d)B$.

Minimize $\frac14\int_{\mathbb R^2}(|d_e|^2+|d_o|^2)\,dt\,dX$ in the infimum sense over real $L^2$ three-vectors $d_e,d_o$ for which a nonzero $W\in L^4(\mathbb R^2;\mathbb C^2)$ satisfies, distributionally,
$$
(\partial_t+i C\partial_X)W=P(d_e)\Re W+i P(d_o)\Im W.
$$
No radial, support, regularity beyond the stated spaces, or common-potential restriction is imposed. The two real channels on the right use independent fields.

## Best known result

Our bounds are $4.59\le J\le10.621484$. For the restricted problem $d_e=d_o$ we prove $J_{\rm same}\ge12.17$. Thus independent parity fields reduce the minimum cost by at least 1.548516. Every admissible field of cost at most 10.63 has $\|d_e-d_o\|_2>0.254\sqrt2$. The unrestricted lower proof uses the degree of a sphere map for a pair of real-linear singular vectors, followed by rational inequalities. The upper proof encloses an explicit mixed-phase trial under stated IEEE arithmetic assumptions. The infimum is attained. At each minimizing control the real kernel has dimension one and the radial crossing is simple.

## What has been tried

A sharp one-speed inverse estimate loses information when applied separately to both channels. Coupling the two estimates through one common weight rules out equal parity fields near the optimum. Retaining parity information raises the lower bound from 4.238 to 4.59. A new imaginary component lowers our previous trial cost from 11.538703 to below 10.621484. Compactness up to translations and scale gives a stability estimate with unknown constants. It does not exclude other stationary profiles with lower cost.

## Why it matters

The two velocities occur at a crossing of a chain of triangular cells with unequal longitudinal hoppings, where even and odd cells sample different quadratures of a complex mode. A shared field would overestimate the cost of producing a singular continuum fermion operator. The unrestricted value sets a benchmark for comparison with lattice-scale fluctuations.

## How an answer can be checked

Supply lower and upper numbers with a proof of the uniform lower inequality for all admissible fields, and an explicit admissible profile or limiting sequence with verified cost at most the upper number. For computer-assisted arguments include code, rigorous quadrature and tail bounds, and verifiable error enclosures. Finite-box eigenvalues alone do not settle this problem.

## Sources

[Lieb, sharp integral inequalities](https://doi.org/10.2307/2007032), [Frank and Lieb, proof of sharp HLS](https://arxiv.org/abs/1010.5821), [Seo, low-dimensional Dirac inequalities, preprint](https://arxiv.org/abs/2611.37607), [related Dirac zero-mode criteria](https://doi.org/10.4171/JEMS/1475). The parity projection and unequal speeds here are part of our question.
