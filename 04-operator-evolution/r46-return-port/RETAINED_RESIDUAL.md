# R46-RCD — complementary residual and a port-blind diagnostic

29 December 2026. Apply [RCD-T2–3, complementary memory elimination](https://github.com/Parveen117/Publications/blob/b881b5ceb8f60432a738e2e8864646cb80a89cb9/papers/relational-cut-dynamics/THEOREM.md) to the established [R46 ladder adapter](../../02-relational-response/NATIVE_RETURN_PORT_R46.md). The upstream R46 arithmetic and ideal electrical interface are unchanged. This is a finite scalar specialization of the RCD quadratic identity, not an identification of scalar voltage with an involutive quantum cut.

## Exact response recovery theorem

For positive normalized series resistance s and shunt conductance g, a fixed source v0 and grounded shunts, let V(v)=sum (v[j-1]-v[j])²/s + g sum v[j]² over the internal nodes j=1..M. The open-terminal balance residual r_j=(v_j-v_(j-1))/s + g v_j + (v_j-v_(j+1))/s for j<M (omit the final term at M). Gradient of V in the hidden coordinates is 2r. The internal Dirichlet matrix H is positive definite, since every nonzero zero-boundary vector has at least g||d||² positive energy. Thus the unique stationary solution v* minimizes V. For d=v-v* with d0=0, expansion cancels the cross term by r(v*)=0, giving

    V(v)-V(v*) = d^T H d = d^T r(v) = r(v)^T H^-1 r(v).

This is precisely the retained complementary-residual cost, and it vanishes iff all internal voltages agree with the stationary solution. It gives the bound ||d||² <= (V(v)-V(v*))/g, conditioned on the actual calibrated g and model. The scalar source-port response (v0-v1)/s only sees v1; changing any further node leaves the port unchanged. No positive cost excess can be recovered from that one reading alone. In a physical measurement the residual can reflect instrument errors, unknown components, model discrepancy or dynamics; it does not uniquely identify which explanation is true.

## Existing R46 fixture replay

Consume the four already-public 20-section settings without re-fitting: series and shunt resistances normalized by the published 1000-ohm reference. Exact backward elimination and forward voltage recovery match every frozen finite port coefficient. Independently evaluate the Dirichlet energy and KCL residual. Add ±1/100 dimensionless voltage to each of 20 internal nodes in each of four settings: 160 deterministic candidate-reading counterfactuals. 152 preserve the port reading exactly, yet all 160 have nonzero residual and positive excess. These are deliberately nonstationary candidate records, not physically realized steady solutions.

The natural experimental extension is an independently calibrated DC bench run retaining input and internal-node voltages and calibrated component errors, then testing KCL residual envelopes before accepting a reduced port model. The no-memory scalar port can legitimately predict ideal terminal admittance; it cannot certify arbitrary hidden states. Dynamic RCD memory has its own physical constitutive and calibration requirements (RCD-T6), so no clock, gravity, constant or new hardware effect is inferred.

```sh
python -B 04-operator-evolution/r46-return-port/retained_residual.py --self-test
python -B 04-operator-evolution/r46-return-port/retained_residual.py
```

[Exact retained residual certificate](RETAINED_RESIDUAL.json) · [Frozen R46 source](CERTIFICATE.json). The replay pins the byte hash of the original certificate.
