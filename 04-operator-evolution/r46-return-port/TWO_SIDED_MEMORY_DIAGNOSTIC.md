# R46 two-sided complementary response: common and adverse residual

29 December 2026 (IST). Written adapter of the [two-sided change calculus](https://github.com/Parveen117/Recognition-Kernel-Framework/blob/05b2b262ae285060adb5b54b4945b55807fa56a4/theorum/TWO_SIDED_CHANGE_MEMORY.md) and [TCM](https://github.com/Parveen117/Publications/blob/b55bc41ca4b344ae1bf632d48a950600d627b16c/papers/layered-shunya/prime-gamma-flux/TWO_SIDED_CHANGE_AND_PRIME_MEMORY.md) to the established [R46-RCD ideal return port](RETAINED_RESIDUAL.md). This uses its existing positive internal Dirichlet matrix H and fixed source v0. H here is the calibrated circuit Dirichlet matrix, not the RPT spectral radial H. No new interaction law, hardware data or new numerical replay.

## Exact two-sided response law

Let v_plus,v_minus be two candidate internal-voltage records with the same fixed source and components of the ideal ladder. Define m=(v_plus+v_minus)/2, d=(v_plus-v_minus)/2, and let v* be the unique stationary internal solution. The source boundary of d is zero and that of m is v0. R46-RCD proves r(v)=H(v-v*) and E(v)=V(v)-V(v*)=(v-v*)^T H(v-v*)=r(v)^T H^(-1)r(v).

From the affine residual law,

    (r(v_plus)+r(v_minus))/2 = r(m),
    (r(v_plus)-r(v_minus))/2 = H d.

Substitution in the positive quadratic form gives

    [E(v_plus)+E(v_minus)]/2
       = E(m)+d^T H d
       = r(m)^T H^(-1)r(m) + (H d)^T H^(-1)(H d).

Proof: write v_±-v*=(m-v*)±d and cancel the two opposite bilinear cross terms using symmetry of H. The two right-hand terms are independently nonnegative because the existing R46 H is positive definite. Their sum is zero iff m=v* and d=0, i.e. both records are the stationary solution. A returned common reading r(m)=0 does not prove the two records stationary. Likewise d=0 does not certify that their shared m is stationary. For calibrated positive shunt g, R46's H≥g I gives the deterministic bound

    [E(v_plus)+E(v_minus)]/2 ≥ g (||m-v*||²+||d||²).

The norm measure uses the existing ideal circuit normalization and is not a bound on uncalibrated physical energy.

## Exact hidden-channel negative control

For M≥2 internal nodes set d=a e_2 with a≠0 and m=v*. Then v_±=v*±a e_2. The source-port reading (v0-v1)/s is the same for both records and equals the stationary reading. Also r(v_plus)=-r(v_minus), so their mean KCL residual is exactly zero. Nevertheless E(v_plus)=E(v_minus)=a² H_22>0. Thus even mean KCL cancellation with stationary port return need not imply two-sided physical stationarity. These candidate records are counterfactual, nonstationary ideal-model readings; they are not two new measured steady states.

## Consequence for measurement design

The signed mean KCL residual and the positive complementary defect must be tested separately on calibrated internal-node records. Retain side identifiers and uncertainty envelopes; do not infer dynamics, irreversible dissipation or a new physical mechanism merely from a record difference. In particular the circuit's positive Dirichlet law cannot be inserted as an assumed positivity theorem on the unrelated Riemann source. It is a concrete domain demonstration of the distinction exposed by the calculus upgrade, using an already established positive response matrix. The prior frozen R46 certificates and all existing measurements are unchanged.
