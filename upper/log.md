# Work log, 17 December 2026 UTC

The starting problem and comparison witness come from the [plane question](../problem.md). This iteration introduces a mixed imaginary companion and independent angular polynomials in all four scalar fields. The earlier witness supplied the interval arithmetic and adaptive quadrature framework, and the reconstruction of site controls. The new profile, its derivatives, the gradient search and Bernstein enclosure are included.

The elementary profile and directional derivative checks **passed** in both channel orders. The initial comparison used the exact sum of squared speeds 376/900. The search screened degrees one through five on a 28 by 28 radial and angular Gauss grid and rescored the rounded coefficients at order 80. It also tried a change of the simplex coordinates for the second channel. With degree five and slow channel first, the selected cost was 10.62145248 on the search grid and 10.62145228 after rounding on the larger grid. With reversed channel order and a coordinate change we found 10.62198061. The additional degree-two asymmetric search allowed a second leading pole and independent odd corrections. No order-92 numerical check in those runs beat the selected profile. No bound is inferred from that search, which allowed combinations without a global denominator check.

The **below 10 screen failed**. The **below 11.3 fallback passed**. The fixed-profile interval check passed, first with an enclosure of width 0.00059 and then with the same coefficients and tighter integration tolerance. The [final enclosure and direct quadratures](replay.txt) satisfy the registered verification tests. The requested global bracket remains open.

For optional search reproduction from this folder, write the intermediate coefficient files to a new directory. Use four process slots and single-threaded BLAS. The filenames encode degree, search order, two coordinate weights and channel order. The selected coefficients were copied from 5-28-1-1-0.txt. Numerical optimizers may return slightly different parameters.

    mkdir exploration
    cd exploration
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python3 ../search.py
    python3 ../asym.py

The separate analytical checks passed at the level of the accompanying proofs. Prior private work already contained the common-weight continuation argument, the parity pairing lemma and conditional simplicity and multiplier conclusions. The proof here obtains the latter two conclusions via a submersion and a common full-measure set of product identities. Channelwise inversion, the constrained Hessian and its finite-dimensional reduction lead to further statements including a conditional global distance inequality. The only compactness assumption for the latter is stated explicitly in [stability.md](stability.md). No search optimizer is assumed to be stationary. The record contains [selected tool excerpts](trace/excerpts.md) reviewed for private information. It is a partial trajectory for this iteration.
