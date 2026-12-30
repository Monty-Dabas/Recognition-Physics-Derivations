# GPIC-P1 — Operational phase recognition and symmetry selection from ordered native returns

30 December 2026 (IST). Mathematical development draft in
Recognition-Physics-Derivations; base ea2145d483b62fc726d88f0d62771db7c9722db8.
This is an independent physics derivation adapter, not a replacement of the
frozen R1–R46 or MP1/MP2 evidence register and not an assigned certified R47.

## 0. What is being developed

[Publications GPIC-1](https://github.com/Parveen117/Publications/blob/faed7861eb1918828832656f45d41d1c42bd9f71/papers/generative-physics-invariant-change/THEOREM.md)
classified elementary invariant change, and proved conditional real-phase
SO(n) versus nonreal-phase SU(n) generation by independently selectable
rank-one odd generators on a connected bipartite carrier graph.
The open question was how to identify the actual phases, rather than assign
them to recover a preferred physics group.

This packet develops a source-typed operational answer: identify elementary
directions from a complete matching process record, recover phase using
ordered path comparisons, show which comparisons suffice and which cannot
be omitted, give exact distinguishing witnesses and a noise/refusal rule.
No fixed physical force is used as a fitting target. The result is a
conditional mathematical construction on a declared finite coherent source
representation; no actual hardware measurement is reported.

## 1. Retained source order and admission

The local mathematical dependencies, at base
ea2145d483b62fc726d88f0d62771db7c9722db8, are:

- [R3](../03-lambda-reference/SEAM_BOND_COMPLEX_STRUCTURE_R3.md):
  the explicit complementary seam/complex structure on a supplied
  positive pair, including its free rate.
- [R30](NATIVE_DIRECTIONAL_LOOP_INTERACTION_R30.md):
  ordered address protocols, actual commutator loops, paired response
  versus signed order and locality boundary.
- [R42](NATIVE_PHASE_GENERATOR_R42.md), especially R42.1:
  exact complete matching-process recovery using the midpoint generator
  and reversal cut; complementary C_V and P_V readouts.
- [R44](NATIVE_COLLECTIVE_EXCHANGE_R44.md):
  an example of a selected native record-exchange family and refinement;
  its swaps must not be silently equated to GPIC's independently selectable
  odd carrier-line directions.
- [MP1](../meta-physics/mp1/THEOREM.md):
  phase/winding and error-tube distinction; the present loop product is
  not declared to be MP1's axis winding.
- [R46](NATIVE_RETURN_PORT_R46.md) and
  [retained residual](../04-operator-evolution/r46-return-port/RETAINED_RESIDUAL.md):
  exact ideal DC port and complementary hidden-state distinction, not a
  coherent phase measurement.

The external mathematical source GPIC-1 is pinned to its own draft
commit faed7861eb1918828832656f45d41d1c42bd9f71, blob
9db9580fff222ad88e83c2df3a5e7de0cd2b5e45. It remains a draft in the
[Publications PR #403](https://github.com/Parveen117/Publications/pull/403).
[SGC](https://github.com/Parveen117/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/layered-shunya/GENERATOR_CLOSURE.md)
supplies the stationary relative generator, and
[RCD](https://github.com/Parveen117/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/relational-cut-dynamics/THEOREM.md)
supplies separately selected complementary-memory couplings. The
published-in-repo written proofs, not their external adjudication, are
the inputs. No generic Hilbert-space, clock, field equation, Born law or
spectral assumption is added as a primitive of the Recognition Kernel.

Use the acquired finite positive matching fibre with a marked orthonormal
basis and an anchored self-dagger involution J0. Work in the faithful
complex coefficient representation of the inherited native cut field;
write i for its represented iota. Each basis line is in one of the
two anchor eigenspaces. This marked basis is part of the measurement
contract, not derived uniquely from the cut. An elementary carrier
edge joins opposite signs i,j (indices i,j should not be confused with
the scalar imaginary unit). With unit complex z define

    X_ij(z)=z E_ij - conjugate(z) E_ji,
    X_ij(z)^dagger=-X_ij(z),   J0 X_ij(z) J0=-X_ij(z).

Here E_ij are matrix units of the declared basis. A physical candidate
source supplies an independently addressable reversible operation
for each admitted edge. The phases and graph are not inputs chosen to
fit a predetermined force.

### GPIC-P1.1 — Complete edge-admission rule and native Cayley realization

For each independently supplied matching-isometric process V, use its
actual full process record (or the R42 complete pair of midpoint
generator and reversal cut), rather than a scalar mean or a contrast
spectrum. Admit V as an oriented unit edge pulse S_ij only if:

1. It fixes every marked basis vector except on two opposite-sign lines.
2. It sends e_j to z e_i with |z|=1 and e_i to -conjugate(z)e_j.
3. The pulse, its reverse and their independently selectable reference
   label are retained. A simultaneous collective operation does not
   establish separately controllable constituent edges.

These are exact operator identities, not a fit to a response value.
If the source fails the test, decline this rank-one adapter. Its phase
is then not inferred by forcing its data into a GPIC edge. With a
calibrated complete V satisfying these identities the edge is identified
by its actual support and orientation; its z is the matrix element
<e_i,V e_j>. Parallel operations are distinct source-labelled edges.

The native rational Cayley rule supplies an exact realization. Put

    C_X(t)=(I+tX)(I-tX)^(-1).

Since X is anti-dagger on a finite positive fibre, I-tX is invertible
for real t (norm of (I-tX)v squared is ||v||²+t²||Xv||²) and C_X
is a matching isometry. On the marked two-plane X²=-I, so

    C_X(t) = ((1-t²)I+2tX)/(1+t²)       [on the pair],
    C_X(1) = X                        [on the pair],
    C_X(1) = I                        [off the pair].

Multiplying by I-tX proves the formula, and the inverse is C_X(-t).
This gives exactly the admitted unit signed exchange above and its
inverse. The phase interpolation is the existing R42 count
integral, with the branch retained; no physical time has been
identified. SGC's factor of two between frame generator and
relative cut generator must still be kept. Conversely an admitted
V determines X uniquely on the plane and X=0 outside. Thus an
arbitrary calibrated complete record can be screened before
introducing the carrier graph. This does not prove that nature
supplies any such independently addressable family.

If only a strictly real scalar port or transition populations are
supplied, the phase part of this admission remains insufficient.
R46's steady DC resistor-ladder source is not thereby qualified
as a GPIC coherent phase source.

## 2. GPIC-P1.2 — Recover relative phase from an ordered path comparison

Let P=(v_0,...,v_m) be a finite oriented path between a=v_0 and
b=v_m. For each ordered edge write S_ij sending e_j to z_ij e_i,
with the reversed operation S_ji=S_ij^(-1), so z_ji=conjugate(z_ij).
Use the retained word

    W_P=S_(v_0,v_1) S_(v_1,v_2) ... S_(v_(m-1),v_m).

Rightmost acts first: the actual pulse order carries the line b to a.
Edges and orientation are source-labelled, including parallel edges.
Successive action on e_b gives

    W_P e_b = w_P e_a,       w_P=product_(edges of P) z_ij.

This proves the path formula for any finite path, including returns
and repeated vertices, without assuming commutation of the full
matrices. For a second path Q with the same endpoints define the
relative process V=W_P^dagger W_Q. It preserves the line b, and

    V e_b = phase(P,Q) e_b,    phase(P,Q)=conjugate(w_P) w_Q.

The eigenvalue statement follows from W_P isometric and W_P e_b=w_P e_a.
Under an anchored diagonal rephase D e_i=d_i e_i, every path amplitude
acquires the same endpoint factor d_a conjugate(d_b); the relative
phase is invariant. In particular a fundamental cycle phase is an
actual readout of such a retained ordered comparison. The entire
relative matrix need not be scalar, and its other columns and order
memory are not reconstructed by this one line reading.

R42's complete complementary contrasts applied to this V give

    <e_b, C_V e_b> = Re phase(P,Q),
    <e_b, P_V e_b> = -Im phase(P,Q),

where C_V=(V+V^dagger)/2 and P_V=i(V-V^dagger)/2. This is exact by
substitution and recovers the signed phase of the marked returned line.
Even if V has -1 on this line the contrast pair is well-defined; the
R42 reversal record prevents a singular midpoint chart from dropping it.

An equivalent coherent norm comparison is available when the source can
retain the two paths in a common phase reference. Put r=W_P e_b and
s=W_Q e_b. Since both have unit norm,

    c = (||r+s||² - ||r-s||²)/4 = Re <r,s>,
    h = (||r-i s||² - ||r+i s||²)/4 = Im <r,s>,
    phase(P,Q) = c+i h.

Expand the squared matching norms; the sign of h follows from the
pairing linear in its second argument. The displayed expressions are
algebraic norm readouts; an actual optical, circuit or quantum coherent
interference protocol requires independently warranted calibration and
access to the reference. No measurement probability law is used to
derive them. Without a shared reference, comparing only ||r||² and
||s||² returns (1,1) for every phase and cannot select a branch. A
single-path populations-only observer of the marked input is blind
even if its noise is zero.

## 3. GPIC-P1.3 — Fundamental cycles give a complete and minimal loop record

For a retained graph of N marked vertices, M independently labelled
edges and C connected components, choose a spanning forest. There are

    beta=M-N+C

nonforest edges, including any parallel operations not chosen on the
forest. For each nonforest edge e=(a,b), compare its one-edge path
with the unique forest path between the same endpoints, keeping their
orientations. This yields one unit phase L_e by GPIC-P1.2.

**Completeness on the declared graph.** Rephase basis lines along each
forest from a root to make every forest z real positive (with unit
normalization it becomes 1). The transformed z of each nonforest edge
is exactly its corresponding relative phase, or its conjugate if the
comparison orientation is reversed. In this frame every edge is
therefore reconstructed from the beta labelled unit phases. Any
closed path phase is their integer-powered product with signs
determined by the path. Thus the phases classify these unit edge
records up to rooted diagonal rephasing; no actual transition
magnitudes, graph or state preparation are reconstructed beyond their
declared retained data. To classify GPIC's Lie algebra on each component,
it suffices to test whether all its L_e are real, equivalently
Im L_e=0. If so, invoke GPIC-1's balanced real branch so(n).
If one is nonreal, invoke its su(n) branch. The associated connected
groups are SO(n) and SU(n) in that model, not claimed local gauge
groups of physical interactions.

**Minimality of loop-phase-only recognition.** No proper subset of these
fundamental cycle comparisons can certify exact balance on every edge
assignment: set forest and every retained chord to phase 1; change just
one omitted chord to i. All queried phases are identical, while the
closure branch in that component changes. The graph, individual edge
unit norms and individual generator spectra are unchanged.

More generally, suppose a testing protocol may query exact phase
products of chosen closed paths, each a single U(1) reading, but not
arbitrary collective nonlinear tests. At the all-1 assignment, k
queries give k integer rows in beta phase-angle coordinates. If
k<beta, there is a nonzero real vector v in the kernel. Choose t small
and nonzero and assign chord phases exp(i t v_e), with at least one
not in {+1,-1}. Every queried closed phase product is still 1.
The same argument applies to a deterministic adaptive protocol along
its all-1 transcript, by induction on the selected queries. Hence
in the worst case beta independent closed-phase comparisons are
needed under this query contract. This is not a lower bound on
arbitrary measurements, simultaneous vector readouts or aggregates
designed to test realness, and for an already demonstrated nonreal
cycle one may stop early. It is an exact recognition-completion
statement on the declared edge record, not a proof that a laboratory
has these interrogation capabilities.

## 4. GPIC-P1.4 — Exact rational phase discriminator (constructed control)

Choose J0=diag(1,-1,1,-1) with four marked lines. Admit the forest
edges 12,23,34 at z=1, and also chord 14. Compare the path
P=(1,2,3,4) with Q=(1,4). In both models each edge generator
has the same rank-two skew spectrum ±i, every individual
pulse preserves norm, and each path sends e_4 to line e_1.

| Constructed model | z_14 | <r,s> | (c,h) | Generated algebra |
| --- | --- | --- | --- | --- |
| real phase | 1 | 1 | (1,0) | so(4), dimension 6 |
| nonreal phase | (3+4i)/5 | (3+4i)/5 | (3/5,4/5) | su(4), dimension 15 |
| sign-twisted control | -1 | -1 | (-1,0) | so(4), dimension 6 |

All values follow exactly from the word action and the unit-circle
identity 3²+4²=5². In the nonreal example the two paths have squared
sum and difference norms 16/5 and 4/5; the squared norms of r-i s
and r+i s are 18/5 and 2/5, hence c=3/5 and h=4/5.
The sign-twisted control demonstrates that a nontrivial loop
product is not itself sufficient for SU(n): the -1 phase is
still real-phase balanced. This comparison extends GPIC-1's
equal-spectrum witness by an exact coherent measurement expression
and a rational, non-quarter-turn phase. These are constructed
algebraic controls, not observed physical data.

## 5. GPIC-P1.5 — Perturbation bound, refusal rule and physical falsifier

Assume each calibrated actual edge pulse S_e and reused estimate
S_hat_e is a matching isometry and

    ||S_hat_e-S_e|| <= delta_e

in the same marked matching operator norm. The inverse has the same
error by adjoint. Telescoping products gives
||W_hat_P-W_P|| <= sum_(e in P) delta_e (count repeats).
For ordered paths P,Q the corresponding complex overlap satisfies

    |<r_hat,s_hat>-<r,s>| <= sum_P delta_e + sum_Q delta_e,

because all four state vectors have unit norm and the pairing is
Cauchy-bounded. This also bounds the error in the imaginary part.
If the imaginary-contrast instrument incurs an additional
calibrated absolute error eta, let Delta be the sum of these
bounds for this comparison.

- Certify the nonreal branch if |h_hat|>Delta for at least one
  fundamental loop in that component.
- If no loop passes this inequality, report that the data have not
  excluded the real branch; do not assert exact balance.
- Exact h=0 for every fundamental comparison establishes the real
  branch on the ideal model. A nonzero error budget alone cannot
  prove exact zero: even an arbitrarily small nonreal phase
  generates the other exact Lie algebra. Balanced certification
  under error would require an independently proved phase-gap or
  an exact source symmetry restricting the phases. That is NOT
  supplied by this theorem.

This is a robust one-sided admission for an idealized matching
source, not a guessed physical noise distribution. At the exact
unit rational nonreal control, any total absolute h error below
2/5 gives guaranteed detection by the strict rule, since
|h_hat|>=4/5-Delta>Delta. This is a derived bound for that
constructed control, not an operating instrument tolerance.

A physical investigation must preregister the admitted complete pulses,
supported basis-line tags, independent controls, phase reference and
measurement-error intervals; evaluate the phase record without first
selecting the preferred symmetry; and attempt to falsify the edge
admission and closure with independent return words. For example a
mode-mixing leakage outside the two declared carrier lines would reject
the exact rank-one adapter rather than license reinterpretation as a
different force. Coherent optical/quantum network path comparison is
one possible supplied laboratory interface, not evidence that actual
gravity or a particle gauge source implements this graph. No physical
spacetime, coupling constants, mass, force, experimental superiority or
local gauge dynamics have been derived.

## 6. Why this belongs here and where to go next

The earlier Publications proof gives symmetry generation *conditional*
on elementary directions and their phases. The present physics
derivation identifies an operational route for recognizing both
directions and the phase distinction from a complete supplied
matching response, using the already developed local R42 operator
recovery and R30 ordered-loop construction. It gives a finite
source-record size beta, exact controls and an uncertainty gate.

The next source-law problem remains separate: derive the marked
elementary operations, graph, relative phase and independently
selectable controls naturally from a physical interaction, rather
than from a calibrated process supplied by a laboratory. RCD's
common-memory couplings and R44's selected exchange law supply
candidate constrained models, but their given graph/weights do not yet
establish this GPIC rank-one coherent interaction family. GPIC's
generated finite comparison-frame groups are not automatically
standard-model gauge sectors. In particular real-valued stationary
R46 port response, fixed mass or a chosen scalar curvature cannot
replace the missing phase ledger.

### Review ledger — written development

Closed within the explicit hypotheses: complete edge-screening
criterion; exact native Cayley realization of an admitted edge;
gauge-invariant oriented word-phase readout, with coherent complement;
spanning-forest phase completion and query-specific minimality;
rational equal-individual-spectrum discriminator and sign-twisted
negative control; deterministic error bound and nonreal-only admission.

New input roles: marked orthonormal comparison basis, independently
selectable reversible rank-one matching pulses, coherent reference
for a phase readout, and supplied error bounds. The mathematical
consequences do not select these inputs from zero alone. This adapter
does not close a physical interaction-law selection, physical gauge
group, a clock or mass, all-depth extension or empirical validation.
No canonical operator code, frozen certificate, register or release
has been rewritten. Written proofs and exact analytic controls only;
no numerical replay or CI claim for this draft.
