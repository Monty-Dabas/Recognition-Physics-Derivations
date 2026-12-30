# GPIC-P9 — Complementary causal recognition, intrinsic sector partition and the common-cone gate

30 December 2026 IST. Continuation of GPIC-P6–P8. No named force, empirical
speed, external spacetime metric or imposed equal-speed normalization is used.
The central question is whether lossless preserved recognition alone forces
every admitted interaction sector to have the same causal geometry.

**Result:** within the scalar-square principal-source class of P8, the
complete directional even-return algebra intrinsically partitions the
retained carrier into causal classes. A nonzero port preserving these
returns can connect only equal-cone classes. Connected return-preserving
exchange forces a single conformal count cone. Mere positive recognition,
lossless complementary completion, common state metric, or even norm-preserving
dynamical mixing does not force that exchange. This nonimplication is
proved by actual R35 source constructions as well as a coupled example.

## 0. Inherited results and type boundary

* [P6](NATIVE_COMPLEMENTARY_RESPONSE_SELECTION.md) distinguishes preservation
  of complementary data from preservation of the response's first odd jet.
  [P7](NATIVE_RECOGNITION_INDUCED_GEOMETRY.md) obtains a positive state
  pairing from the ordered signed return Q=-BA on the full admitted fibre;
  equality of Q is the marked state-geometry transport criterion. It does
  not identify Q with a spatial propagation pencil.
* [P8](NATIVE_OPERATIONAL_CAUSAL_GEOMETRY.md), P8.1–2, derives the
  positive principal pencil A(k) from the actual unitary Laurent source,
  its trace form C and the exact scalar-square gate. P8.3–4 prove the
  full R35 fixed-threshold operational velocity disk. P8.5 shows the
  deficit after incomplete observation; P8.6 already separates finite
  graph dynamics from a microscopic finite support cone.
* [SSC-T1–6](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/layered-shunya/prime-gamma-flux/SHUNYA_SCALE_CORRELATION.md)
  preserves a typed complementary balance and derives an explicit
  scale correlation identity, not arbitrary contraction or equal
  spatial propagation. [SSFT-T3,T6](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/layered-shunya/prime-gamma-flux/SHUNYA_SOURCE_FAITHFULNESS.md)
  recover the signed original source from both retained channels, not
  an intertwiner between different spatial transports.
* [RCG-1–7](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/cut-recognition-generated-change/THEOREM.md)
  proves orthogonal innovations and signed change representation for
  retained adequate repairs. [AEG-1–6](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/9d8bb664d4911aa371d081732b64eadb8802a426/calculus/04-emk-connection/ADAPTIVE_EMK_GEOMETRY.md)
  gives least joint positive recognition extensions for a declared
  family, not equality of the responses of that family.

We use P8's finite admitted positive sources. In positive orthonormal
frames let sector a have nonzero finite-dimensional carrier H_a and
Hermitian first count jets A_ai. The direction labels i=1,...,d and
forward event count must refer to the **same marked comparisons** when
a and b are compared. A universal common event count, coordinate
identification and physical clock are not inferred by this convention.
Write A_a(k)=sum_i k_i A_ai for real covectors k. With

    C_a,ij = Re tr(A_ai A_aj)/dim H_a,

the scalar-square branch inherited from P8 is

    A_a(k)^2 = q_a(k) I_a,  q_a(k)=k^T C_a k.          (P9.1)

No independent metric enters C_a. It is positive semidefinite, positive
definite iff the A_ai are real-linearly independent. For d>=2 and
C_a>0 the P8 proof yields the symmetric expectation hull

    K_a = {v : v^T C_a^(-1) v <= 1},

with support h_a(k)=sqrt(q_a(k)), dual future cone tau>=h_a(k), and
tangent count cone T>=0, X^T C_a^(-1)X<=T^2. The words "common cone"
in P9.1–5 refer to this **principal** cone; equality of actual reliable
packet domains needs further source-specific realizability (P9.6).
For semidefinite C the even-return arguments below still hold, with
ellipsoid image C^(1/2) of the unit ball as the symmetric formal hull;
it can be degenerate and need not be the actual expectation hull in
rank one. We do not impose (P9.1) on arbitrary inputs or all fields.

## P9.1 — Exact cross-sector complementary-return gate

For any nonzero linear port L:H_a -> H_b, with no isometry required,
define the ordered directional signed and even-return defects

    D(k)   = A_b(k)L - L A_a(k),
    D_2(k) = A_b(k)^2 L - L A_a(k)^2.

These compare the same source-directed change before and after the
port. The even return is the paired signed transport (square; the sign
of the individual jet need not be retained). Direct multiplication gives

    D_2(k) = A_b(k)D(k) + D(k)A_a(k)
           = (q_b(k)-q_a(k)) L.                        (P9.2)

Consequently the following are equivalent on the scalar-square branch:

1. C_a=C_b.
2. D_2(k)=0 for every real k, for this nonzero L.
3. D_2(k)=0 at the d(d+1)/2 marked probes e_i and e_i+e_j (i<j).
4. On the positive d>=2 branch, the principal future cones agree.

Proof: 1 implies 2, 2 implies 3; 3 and L != 0 first give equality
of diagonal entries, then 2(C_b,ij-C_a,ij)=0 by polarization. For 4,
the support function of K determines its compact convex hull and
h(k)^2 determines C by the same polarization. Thus 1 <=> 4.
In particular preservation of the **full signed** transport, D=0
for all k, implies 1 without postulating a shared metric. That is
a sufficient stronger bridge, not equivalent to mere cone equality.

The number of scalar probes is sharp as an unstructured quadratic-form
test: fewer than dim Sym_d homogeneous linear evaluations admit a
nonzero symmetric matrix B in their kernel. I+epsilon B stays positive
definite for small nonzero epsilon and agrees with I at the probes but
not elsewhere. These forms need not be excluded by the scalar-square
class: one can realize any positive form by linearly combining a real
Clifford pencil in d directions. For existence, on the real exterior
algebra of R^d use wedge by e_i plus its Euclidean adjoint contraction;
the relations on the exterior basis are A_i A_j+A_j A_i=2 delta_ij I.
A square root of the positive form gives the desired linear combination.
Only the algebraic probe count, not optimal experimental measurement
cost, is inferred.

## P9.2 — Intrinsic causal classes and exchange rigidity

One can start even before sector labels are available. For an arbitrary
finite Hermitian source pencil A_i on the full positive carrier, form
R_ij=(A_i A_j+A_j A_i)/2. The existence of an orthogonal decomposition
into nonzero reducing subspaces, each with scalar-square pencil, is
**equivalent** to

    [R_ij,A_h]=0 for every i,j,h.                       (P9.3a)

Necessity follows by block restriction: in each reducing sector R_ij
is scalar. Conversely, each R_ij then commutes with every polynomial
in the A_h, in particular with every other R_kl. The finite commuting
Hermitian family has simultaneous orthogonal eigenspaces (diagonalize
one and restrict the others to its invariant eigenspaces, repeating).
Every A_h preserves each joint eigenspace by (P9.3a). On that space
R_ij=C_ij I, so A(k)^2=(k^T C k)I; selfadjointness gives positivity
and the trace formula in P8 recovers exactly those coefficients.
Thus the maximal joint eigenspaces are the canonical causal classes,
derived directly from the source, not put in by force labels. They
may be degenerate, or contain several inequivalent signed
representations. If centrality fails, there is no such orthogonal
reducing scalar-square decomposition; no Lorentzian premise may
be substituted for that failure. This centrality gate is a property
to *test* on the completed source, not a new assumption about all
interaction responses.

On H=direct sum_a H_a let A_i=direct sum_a A_ai. Define the joint
even-return operators

    R_ij = (A_i A_j + A_j A_i)/2
         = direct sum_a C_a,ij I_a.                    (P9.3)

They are commuting Hermitian operators in the inherited state pairing.
Put a~b iff all their ordered entries C_a,ij=C_b,ij. Let the distinct
quadratic forms be C^(1),...,C^(m), and E_l the orthogonal projector
onto the sum of sectors with form C^(l). Then the real unital algebra
generated by all R_ij is exactly

    R = { sum_l r_l E_l : r_l real }.                   (P9.4)

In particular its dimension is m, and the minimal nonzero idempotents
E_l (its primitive central projectors) select the causal classes without
any force labels. They are uniquely determined by the even algebra.

Proof: containment in the displayed algebra is immediate. For every
distinct pair l,n the polynomial k^T(C^(l)-C^(n))k is nonzero. The
finite product of these polynomials is nonzero (a polynomial ring over
R has no zero divisors); it cannot vanish at all rational k. To see
the latter property, induction on the number of variables uses that
a nonzero univariate polynomial has finitely many roots. Choose such
a rational common probe k0. The distinct numbers lambda_l=q_l(k0)
are the eigenvalues of A(k0)^2=sum_ij k0_i k0_j R_ij. The interpolation

    E_l = product_(n!=l)
          (A(k0)^2-lambda_n I)/(lambda_l-lambda_n)       (P9.5)

evaluates to identity precisely on its class and zero on the others.
This proves reverse containment, uniqueness and minimality. The
one-class case has E_1=I and needs no separation probe. Each joint
class's C is read from R_ij or the finite probes in P9.1. A faithful
linear representation of the return algebra must distinguish the m
linearly independent nonzero projectors; one scalar per class suffices
for its diagonal return ledger. This says nothing about how many
coordinates suffice for full signed states, dynamics or detectors.

For arbitrary linear endomorphism S, the commutant of R is exactly
direct sum_l End(E_l H) (over the carrier's scalar field). Indeed
[S,E_l]=0 for every l iff S is block diagonal by class; such an S
commutes with each R_ij. In particular all state-isometric
return-preserving symmetries may mix within a causal class but none
can transmit a nonzero component between different classes. Conversely
equal C allows arbitrary even-return intertwiners on those fibres,
including isometries when dimensions allow; preservation of the signed
A_i or the full source may restrict them further.

Construct the graph on admitted sectors using as edges any already
available **nonzero** return-preserving port, testable by (P9.2);
ports can be directed but use the underlying undirected graph for
equality. Along every path the C are equal. Thus if the graph is
connected, a common principal cone and positive-branch conformal
count form follow. If it is disconnected, each component has a common
C, but two disconnected components can happen to have identical C;
the intrinsic classes are the coarser partition by equality. The
converse is that all possible nonzero even-algebra intertwiners, not
necessarily physically available ones, generate precisely the
intrinsic classes. If the actual recognized exchange action is
transitive on the sectors while preserving the same returns, m=1.
More generally, if the actual full-source exchange action preserving R
is irreducible, then any E_l would define an invariant subspace, so
necessarily m=1. These conditions are sufficient, not inferred from
ordinary losslessness.
This is the exact conditional common-geometry theorem; no equal C or
external spacetime metric is an input. It identifies the missing
*transport-recognition* premise rather than declaring it a new
axiom of nature.

## P9.3 — Quantitative geometry mismatch from incomplete transport

Use the operator norm induced by the two recovered positive pairings,
or the Hilbert–Schmidt norm for rectangular L and D. Both satisfy
||YD|| <= ||Y||_op ||D|| and ||DY|| <= ||D|| ||Y||_op.
Selfadjointness and (P9.1) imply ||A_a(k)||_op=sqrt(q_a(k)).
Taking norms in (P9.2), if the sum of the roots is nonzero,

    |sqrt(q_b(k))-sqrt(q_a(k))| <= ||D(k)||/||L||,      (P9.6)
    |q_b(k)-q_a(k)| = ||D_2(k)||/||L||.                 (P9.7)

If both roots vanish, A_a=A_b=0 in that direction and the same
inequalities hold. No dividing by a vanishing norm of L is permitted.
For the positive d>=2 branch, (P9.6) controls the difference in
directional support speeds, not just their average. It is sharp:
for fixed k use a rank-one map from a unit + eigenvector of A_a(k)
to one of A_b(k) (zero root permits any vector); then D=(h_b-h_a)L.
For the two pencils A_bi=s A_ai with s>=0 and identical carrier,
L=I reaches equality for every k, using the operator norm.
With Hilbert–Schmidt norm the same scaled identity saturates because
A_a(k)^2=q_a(k)I.

On a path of nonzero ports L_e, sum the right side of (P9.6) by
the triangle inequality. If uniformly ||D_e(k)||/||L_e|| <=
epsilon_e ||k||_2 in the common address coordinates, then

    |h_b(k)-h_a(k)| <= (sum_e epsilon_e) ||k||_2.

The bound can take the infimum over available paths. In particular
the Hausdorff distance of the two positive principal velocity
ellipsoids is bounded by that path cost. For completeness, if all
unit-direction supports differ by at most delta, each convex compact
set is contained in the other plus the Euclidean address ball of
radius delta: otherwise separation of the point from the closed
convex Minkowski sum provides a unit covector contradicting the
support bound. The reverse inequality follows from those containments.
The Euclidean norm here specifies an optional coordinate error budget,
not an independently supplied physical metric. The equality and
directionwise tests do not need that budget.

## P9.4 — Coordinate and signed-transport boundaries

If the known address comparison instead sends k -> Bk and the
declared event calibration introduces a multiplier s>0, a nonzero
port satisfying A_b(Bk)L=s L A_a(k) implies

    B^T C_b B = s^2 C_a

by squaring and polarization. The same holds for the even comparison
A_b(Bk)^2 L=s^2 L A_a(k)^2. Conversely this congruence suffices
for the even comparison on the scalar-square branch. Neither a
sector-dependent relabeling nor independent rescaling of clocks is
a derivation of a common metric in a single physical comparison.
If the common address map is invertible, the statement is precisely
one of congruence; no absolute speed unit results.

Equal even returns need not imply signed exchange. Take d=3 and
Pauli matrices X=[[0,1],[1,0]], Y=[[0,-i],[i,0]], Z=[[1,0],[0,-1]].
The tuples (X,Y,Z) and (X,Y,-Z) are Hermitian and both give C=I_3.
Their ordered triple products equal +iI and -iI. A port satisfying
all three signed intertwining equations would intertwine the products,
so -i L=i L; L=0. The two even geometries coincide despite opposite
signed orientation. This is an exact algebraic control, not a claim
that these are newly derived material interactions.

Outside (P9.1), even an invariant nonzero signed port can connect
only a shared subrepresentation while the rest of a sector has
other speeds. E.g. the identity inclusion of a two-direction
Clifford pencil (X,Z) into the first block of (X,Z) direct sum
(2X,2Z) is an isometric signed intertwiner, yet its target has
fastest principal support 2||k|| instead of ||k||. Full positive
equivalence of entire pencils would suffice to transfer the
principal spectrum without scalar-square, but mere nonzero
intertwining would not.

## P9.5 — Exact obstruction: complementary preservation is weaker

Use the actual R35 sixteen-role Laurent source Z(z,w) from P8. Its
unitarity, Z(1,1)=I and Hermitian jets A_x,A_y with
A_x^2=A_y^2=I/2 and A_x A_y+A_y A_x=0 are frozen source identities.
Form positive source sectors on the same marked address lattice,
using one joint block count n with block rule

    U = diag(Z,Z^2).

The second sector executes two native source updates per common
block while the first executes one. This is an explicit admissible
source construction, not an assertion that the primitive event
scheduler of nature spontaneously does this. No closure law in P6–8,
SSC, SSFT, RCG or AEG prohibits it merely by source preservation.
Both finite Laurent branches are exactly unitary. The ordered
complementary source pair is fully retained, with norm conserved,
both marked branches decoded exactly, and the same Euclidean
carrier pairing available in both (it can be recovered by P7 from
identical full marked signed ports: take an anchor and its
orthogonal directions, A=I, B=-I on the complementary fibre).
The derivative product rule at identity gives jets A_i and 2A_i:

    C_1 = I_2/2,  C_2 = 2 I_2.

There are two intrinsic classes, despite lossless preservation.
This example uses one common block clock, not two independently
renormalized count units. The same difference can also be obtained
without repeating native time steps, by using the common one-step
catalogue Z(z,w) and Z(z^2,w^2) on the same marked address lattice:
the second is the first acting on the four parity cosets with twice
the address displacement. It is unitary, with the same doubled
jets, and its longer address shifts are explicitly declared.
Neither source preservation nor state-metric reconstruction fixes
a common range catalogue or event scheduler.

An unmarked combination can conceal these classes. Use the rational
pointwise orthogonal mixer S=[[3I/5,-4I/5],[4I/5,3I/5]] and set
U'=S U S^*. The off-diagonal Laurent block is (12/25)(Z-Z^2)
and is nonzero since its derivative is -12 A_i/25. U' is exactly
unitary, fully decodable by S^*, and has the same two even-return
classes, now in a different observed basis. This is a coordinate
mixing example, not irreducible physical coupling.

A separate genuinely coupled local equation gives a stronger
principal-symbol counterexample. In two common spatial coordinates
take H=R^2 direct sum R^2 complexified, A_1=diag(X,2X),
A_2=diag(Z,2Z), and V=[[0,I],[I,0]]. The constant-coefficient
first-order system for smooth rapidly decaying states is

    i partial_t psi = -i sum_j A_j partial_j psi + V psi.

Both A_j and V are Hermitian. Direct differentiation yields
partial_t(psi^*psi)+sum_j partial_j(psi^* A_j psi)=0, since
the V terms cancel. Integration gives total norm preservation.
Its off-diagonal V really exchanges the two sector amplitudes:
the contribution to partial_t||psi_1||^2 at any point is
2 Im(psi_1^*psi_2), opposite in sector 2, and need not vanish.
In Fourier address variables the Hermitian generator is A(k)+V;
its exponential is unitary and exactly recoverable for every
k,t. The principal characteristic determinant is nevertheless

    det(tau I-A(k)) =
        (tau^2-||k||_2^2)(tau^2-4||k||_2^2),

since V is order zero. Thus this nontrivially coupled
norm-preserving model has two distinct characteristic cones.
It does not preserve the R_ij under the mixing V:
[R_11,V] has off-diagonal blocks -3I and +3I. This is a
constructed differential model (time and space coordinates are
given here), not a native derivation of an independent physical
clock or its full localized operational packet spectrum.

## P9.6 — Full operational transfer and the actual different cones

A principal jet port need not transfer all dispersed states.
For full finite Laurent operators U_a,U_b on a common marked lattice,
suppose L is a pointwise isometry and

    U_b(z)L=L U_a(z) as Laurent polynomials.            (P9.8)

Extend L pointwise to spatial states. Coefficient comparison proves
that L commutes through evolution on every count, and it commutes
through every address projection P_D. Thus

    ||P_D U_b^n L psi||^2 = ||P_D U_a^n psi||^2,

including total norm, all detector fractions and arbitrary localized
finite preparations in the transferred image. This transfers every
fixed-threshold packet realization exactly. If L is an isometric
bijection the same argument with L^* gives equality of the entire
reliable velocity sets; for a proper embedding the reverse inclusion
requires further adequacy. Necessity of full Laurent correspondence
for equality of detector fractions alone is not claimed.

For U=diag(Z,Z^2), P8 proves that each interior velocity of the
disk of radius c0=1/sqrt(2) and every limiting boundary direction
is realized by compact localized initial packets and fixed
positive detection fractions, with localization o(n) at count n,
and no reliable exterior packet has larger asymptotic speed.
The same all-direction realization for Z^2 follows directly:
the evolution=(Z)^(2n). In P8's finite packet estimate select
even terminal counts m=2n growing without bound (e.g. m=2L^3,
initial width L^2; error O(L^(-1)) and width/count O(L^(-1))
still hold). A packet of original displacement m v appears at
common block count n with velocity 2v. Conversely any localized
sequence at n under Z^2 is a Z sequence at m=2n with half
the reported velocity, to which R38's upper theorem applies.
Thus the exact closed asymptotic reliable velocity disks are
respectively radius 1/sqrt(2) and sqrt(2). For Z(z^2,w^2),
each parity coset is unitarily identified with the original
lattice by x=2y+epsilon. This multiplies displacement by two,
changes detector and initial widths by at most the fixed factor
two plus a bounded offset, and preserves norm fractions. In the
finite direct sum of cosets every exterior fraction tends to zero
by the componentwise bound while one coset realizes each target.
This gives the same faster operational disk.

The combined direct sum has the larger disk as its closed asymptotic
reliable velocity set: one may prepare the fast branch for every
interior/limiting direction, and a detector outside the larger
cone receives vanishing fraction by the finite sector sum and the
two separate upper bounds. Conjugation by S preserves all address
fractions pointwise, so this is also the mixed representation's
overall cone. Yet the two marked retained classes have different
cones. A single fastest measured cone is not evidence that all
interaction sectors share it. The support front at thresholds
vanishing with count is a separate notion already distinguished
in P8.

## P9.7 — Result and the next native gate

The strongest conclusion that follows from the existing preserved
recognition framework in this domain is a **canonical causal
partition** and an exact, quantitative common-geometry selection
criterion. If the actual complementary preservation ports between
different interaction responses intertwine the same marked directional
even returns, a connected portfolio must have one common C:
the conformal count light cone is then selected by preservation,
not fitted to a target force. To derive one physical geometry for
all material sectors, the next task is to construct those nonzero
transport-recognition ports from the already admitted actual source
relations (or prove adequate joint dynamics with this property),
identify a common count and address comparison, prove the relevant
scalar-square and operational conditions, and validate the physical
calibration. No existing source-preservation theorem above supplies
that missing implication, as the counterexamples demonstrate.
No assertion about gravity, electromagnetism or other material
force speeds is made on this basis.

## Reproduction and evidence

[Exact Python verifier](../04-operator-evolution/gpic-common-causal-geometry/verify.py)
and [frozen certificate](../04-operator-evolution/gpic-common-causal-geometry/CERTIFICATE.json)
check the pinned theorem/helper bytes, reconstruct the full original
R35 Laurent source, check the power, dilation, mixed source, port
and return-projector identities, and test rational/Gaussian-rational
controls for the proofs. The finite checks corroborate, not replace,
the all-input proofs and P8's already proved operational inequalities.
[Dedicated CI](../.github/workflows/gpic-common-causal-geometry.yml)
replays normal and optimized Python and verifies upstream pinned bytes.
