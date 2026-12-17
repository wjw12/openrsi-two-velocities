# Plane lower bounds at two crossing speeds

The [problem and scalar proof](lower.md) give the full definitions. The action is a quadratic control cost for a zero of the continuum operator over the whole plane. These are lower bounds for that operator only. A conclusion for the lattice would require a separate comparison.

* [Weighted spherical proof](spherical.md) gives $J\ge4.59$ for all admissible fields. The [first method](lower.md) gives $J\ge4.238$ via a shared amplitude change instead of the angular constraint.
* [Common and nearly common fields](parity.md) gives $J_{\rm same}\ge12.17$. Every pair of action at most 10.63 must have $\|d_e-d_o\|_2>0.254\sqrt2$. A low-cost plane profile therefore requires an alternation between cells.
* [Sharp scalar inverse estimate](extremal.md) identifies equality profiles in an auxiliary one-speed problem, explaining what further information must come from coupling the speeds and parity fields.

For the verification use standard Python 3.9 or later without disabling assertions. No data or extra packages are required. Start with [the checks](gate.md) and [calculation record](log.md).

~~~sh
python floor.py
python sphere.py
python parity.py
~~~

The previous direct bound $\pi c_1/2$ and the bound $\pi^2 c_1/2$ conditional on [Seo, Corollary 1.2](https://arxiv.org/abs/2611.37607) follow from the scalar Cauchy transform and Hölder. Both are below 1.43 by $\pi<22/7$, $\sqrt{19}>4.35$. Our proofs use only the nonsharp mapping property of the Cauchy transform, an immediate consequence of [Hardy–Littlewood–Sobolev, Frank and Lieb, Eq. (1.1)](https://arxiv.org/abs/1010.5821). [Frank and Loss](https://doi.org/10.4171/JEMS/1475) give context for sharp zero-mode criteria, and [Taimanov, Section 5.3](https://arxiv.org/abs/math/0512543) discusses geometry and two-dimensional Dirac estimates. These comparisons do not establish priority of the auxiliary inequalities.
