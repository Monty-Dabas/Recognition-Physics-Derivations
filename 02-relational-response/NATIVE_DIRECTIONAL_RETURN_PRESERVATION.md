# GPIC-P10 — Two-moment return recognition, exchange rigidity and minimal repair

30 December 2026 IST. Continuation of the merged GPIC-P9 (PR #42).
No force, physical clock, spatial metric or equality of sector speeds is
inserted. We ask what finite *recognition of directional returns* actually
forces P9's nonzero common-geometry port.

**Results.** Full first-moment preservation of the directional even
returns is not sufficient on an isometric retained port: an explicit
three-scale R35 construction proves this even when all directions are
recognized. First and second moments together are necessary and sufficient
for the return to intertwine. A single rational separating direction
then suffices for the entire even-return algebra. For an invertible
lossless exchange on the joint carrier, even the one weighted return
correlation at its attained maximum is a complete gate. Departures from
that maximum give the exact cross-class exchange mass and sharp repair
bounds; the least retained all-return closure and required complementary
memory are derived. These tests do not identify a material interaction
or prove that nature imposes the selected preservation comparison.

## 0. Inherited domain and source types

Use [P6](NATIVE_COMPLEMENTARY_RESPONSE_SELECTION.md) for the distinction
between information preservation and comparison-law invariance,
[P7](NATIVE_RECOGNITION_INDUCED_GEOMETRY.md) for the recovered positive
state pairing, [P8](NATIVE_OPERATIONAL_CAUSAL_GEOMETRY.md) for the
directional Hermitian pencils and actual R35 Laurent source, and
[P9](NATIVE_COMMON_CAUSAL_GEOMETRY.md) for the centrality gate,
canonical scalar-square classes, rational separating-probe construction,
and common-cone criterion. The [SSC/SSFT and RCG pins in P9](NATIVE_COMMON_CAUSAL_GEOMETRY.md#0-inherited-results-and-type-boundary)
supply typed complementary balances/source recovery and lossless
orthogonal innovations, not physical equality of directional responses.
The [P3](NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md) least stable recognition
extension supplies the general closure principle.

Work in finite admitted positive carriers and their recovered orthonormal
frames. Adjoint and Hilbert–Schmidt norm are those of this state pairing,
not a spacetime metric. A and B below denote source and target carriers.
On a central scalar-square source, P9 gives
R_ij=(A_i A_j+A_j A_i)/2, and the even probe R(k)=A(k)^2.
Its joint classes E_l carry the form C_l and eigenvalue
r_l(k)=k^T C_l k. On two compared carriers the direction labels and common
count have the marked meanings stipulated in P9, not independent
physical calibrations. All results about a single Hermitian return
apply even without scalar-square centrality; the identification of that
return with the *entire* directional algebra needs P9's finite centrality.

## P10.1 — The two-moment gate is exact

Let L:A -> B be an isometry of positive retained carriers (L*L=I_A).
Let R=R_a(k) and T=R_b(k) be Hermitian returns. Define

    M_1=L* T L,  M_2=L* T^2 L,
    D=T L-L R,  E=M_1-R,  P=L L*.

Exact expansion, without a metric selection or dynamics axiom, gives

    D*D = M_2-M_1 R-R M_1+R^2
         = L* T (I-P) T L + E^2.                      (P10.1)

Indeed T L=P T L+(I-P)T L=L M_1+(I-P)T L, so
D=L E+(I-P)T L with the summands in orthogonal ranges. Both terms
on the right are positive semidefinite. Consequently

    T L=L R    iff    M_1=R and M_2=R^2.              (P10.2)

The forward implication follows by repeated intertwining and L*L=I.
For the reverse implication (P10.1) gives D*D=0, hence D=0. If the
first reading matches exactly but the second fails, its excess

    M_2-R^2 = [(I-P)T L]* [(I-P)T L]

is precisely the positive discarded-return cost of the incomplete
observer, rather than an inferred negative source. In particular the
spectral norm of this excess is the squared operator-norm defect;
its trace is the squared Hilbert–Schmidt defect. Under imperfect
first and second readings the exact identity gives

    ||D||_op^2 <= ||M_2-R^2||_op + 2||R||_op ||E||_op.

This follows by expanding D*D=M_2-R^2-E R-R E and the triangle
inequality. No claim is made for a non-isometric, uncompleted port.

## P10.2 — One separating direction suffices; least missing memory

Apply P9.2 to the direct-sum even algebra of A and B. There are
finitely many distinct C across both. There exists a rational k_0
with distinct values for distinct forms: avoid the finite product of
the nonzero quadratic pair-difference polynomials. A shared form
gets exactly the same value on both carriers; distinct forms get
different values. Then P10.2 at this single k_0 implies
T(k_0)L=L R(k_0). Every polynomial intertwines, including the
Lagrange polynomials selecting all joint classes by their value at
k_0. Write their restrictions to the two carriers as E_l^a,E_l^b,
allowing zeros where a class is absent. Thus

    E_l^b L=L E_l^a   for every l,
    R_b,ij L=L R_a,ij   for every i,j.

Conversely full directional even preservation implies the two
moments at k_0. For a nonzero port from a sector with a distinct
form, no target component in that form means its class projector
is zero, contrary to isometry. Hence source-sector complete
two-moment recognition forces the P9 common cone wherever transfer
is nonzero. It is a test chosen from the actual finite source,
not a universal predetermined direction, a physical spectral meter,
or a proof of full signed transport. For an unseparating probe,
equal eigenvalues can hide distinct forms.

For incomplete recognition, let K be the least T(k_0)-invariant
subspace containing im L. Since each E_l^b is a polynomial in T,
any such K contains E_l^b im L. Conversely their orthogonal sum
contains im L and is invariant under every even return. Therefore

    K = direct sum_l im(E_l^b L),
    dim K = sum_l rank(E_l^b L),
    complementary dimension = sum_l rank(E_l^b L) - dim A.  (P10.3)

This is the actual least all-return recognition extension within B.
It follows without selecting a target memory dimension. The first
missing layer is im((I-P)T L) with dimension its rank; adding just
this layer is necessary for one further application. Additional
orders can be necessary; the full polynomial closure is finite.
For a one-form source, K may contain multiple classes even when the
first moment appears perfect. Completed recognition keeps those
classes separate; it does not force them to share a geometry.

## P10.3 — Exact exchange ledger and one-scalar rigidity

Let U be any unitary exchange on a joint positive carrier and R=R(k_0)
a separating Hermitian return with distinct eigenvalues r_l on
orthogonal E_l, ranks n_l. The source/target space and return labels
are fixed; a change of representation conjugates everything together
and is not this comparison. Define the nonnegative, ordered exchange
mass

    m_ab=||E_a U E_b||_HS^2.

Both the column sums and row sums are n_l by unitarity:
sum_a m_ab=tr E_b=n_b, sum_b m_ab=n_a. The total weighted directional
return correlation has the exact loss

    D_R = tr R^2 - tr(R U* R U)
        = (1/2) ||R U-U R||_HS^2
        = (1/2) sum_ab (r_a-r_b)^2 m_ab.              (P10.4)

To prove the last equality, R U-U R has orthogonal matrix blocks
(r_a-r_b)E_a U E_b. The first equality follows by expanding the
squared norm and cyclic trace; the two cross traces agree and are
real. Equivalently sum_ab r_a r_b m_ab=tr(R U* R U) and both
marginals give the diagonal squared terms. Every term in the deficit
is nonnegative. Thus the maximum tr R^2 is attained (e.g. by I),
and attainment is equivalent to zero cross-class exchange, then
commutation with the whole even algebra. This is **one precisely
specified aggregate reading**, not arbitrary scalar norm conservation.

The class-normalized preparations E_b/n_b have returned reading
u_b=tr(E_b U* R U)/n_b. Their weighted deficit is

    D_R=sum_b n_b r_b(r_b-u_b).

In particular if all class means are preserved, then D_R=0 and U
preserves the full return algebra, although individual states were
not tested. Even all but one mean suffice because
sum_b n_b u_b=tr R. In a generic separating probe, this is an exact
source-based discrimination experiment in the mathematical model.
If a class mean changes, opposite changes in another may hide it
in the unweighted total which is invariant for all U. That total
alone selects nothing.

Let delta=min_{a!=b}|r_a-r_b|>0, Delta=max_{a,b}|r_a-r_b| for
at least two classes, and m_off=sum_{a!=b}m_ab. Then

    delta^2 m_off/2 <= D_R <= Delta^2 m_off/2.         (P10.5)

Each bound is sharp by a nontrivial unitary rotation mixing
only one equal-dimensional direction in the attaining pair.
For one class both quantities vanish; no positive gap is needed.
For all marked directional tensor entries, directly summing the
identity gives

    sum_ij ||[R_ij,U]||_HS^2
           = sum_ab ||C_a-C_b||_F^2 m_ab.

This is independent of choosing a separating probe (the coordinate
Frobenius convention is merely a declared reading budget).
It is not an external physical action or an inferred penalty law.

## P10.4 — Least state-pairing repair, signed encounter control

For a Hermitian local encounter generator V, the nearest generator
that preserves the even-return algebra in Hilbert–Schmidt norm is

    V_0=sum_l E_l V E_l,

uniquely: retained diagonal blocks and discarded off-diagonal blocks
are orthogonal in the matrix pairing. Its squared change equals
sum_{a!=b}||E_a V E_b||_HS^2; the same identity and gap bounds as
P10.5 apply to the commutator. This is a conditional nearest-repair
problem in an inherited pairing, not a reason that actual interactions
must realize V_0.

For a unitary encounter U, the nearest commuting unitary can also be
characterized exactly. Within each class let s_li be the singular
values of E_l U E_l on im E_l (all between zero and one).
For W=direct sum_l W_l unitary,

    ||U-W||_HS^2=2N-2 Re sum_l tr(W_l* E_l U E_l).

A singular-value factorization B_l=X_l diag(s_li)Y_l* gives
Re tr(W_l* B_l)<=sum_i s_li because the diagonal entries of
Y_l* W_l* X_l have absolute value at most one. Taking W_l=X_l Y_l*
attains this. Therefore the optimal squared unitary repair cost is

    d_U^2=2 sum_li (1-s_li),
    m_off=sum_li(1-s_li^2),
    m_off <= d_U^2 <= 2 m_off.                         (P10.6)

When blocks are invertible the unitary polar factor is unique:
each positive singular direction must have diagonal entry one,
forcing the unitary to equal identity in that factorization.
Zero singular values leave an arbitrary unitary completion on the
null directions. The lower bound is attained by an exchange of
two directions with zero diagonal return; the upper factor is
approached in small nonzero rotations as s approaches one.
Together P10.5 and P10.6 explicitly control nearest return-preserving
unitary repair by the measured correlation deficit. No choice of
comparison cost beyond the declared state-pairing norm is inferred.

For an encounter generated by signed Hermitian V on the recovered
positive carrier, the rational Cayley update

    U(t)=(I+i t V/2)(I-i t V/2)^(-1), t real

is exactly unitary. Its denominator is invertible as V is Hermitian;
U(t)+I is invertible and the inverse Cayley map recovers V for
t != 0. Therefore return-preserving U(t) at any nonzero t is
equivalent to return-preserving V. Here t is a short signed comparison
parameter, not an externally assumed physical clock.

An additional local test exposes why first odd observation can
miss leakage. With initial unit x in class b,

    <x,U(t)* R U(t)x>
      = r_b + t^2 sum_a (r_a-r_b)||E_a V x||^2 + O(t^3).

Use U(t)=I+i t V-t^2 V^2/2+O(t^3); the first derivative
vanishes for every within-class state because R is scalar there,
while ||U(t)x||=1 gives the stated sum by projecting into the
different classes. For a generic separating R, suppose all
class-averaged quadratic coefficients c_b vanish, starting from
maximally mixed states. Then

    -sum_b n_b r_b c_b
        = (1/2) sum_ab (r_a-r_b)^2 ||E_a V E_b||_HS^2,

since V=V* makes the block weights symmetric. Zero therefore implies
all off-class generator blocks vanish. This is a second-order
local necessity and sufficiency; first-order stationarity alone
holds even for arbitrarily strong off-class V.

## P10.5 — Actual source counterexample to the first-moment shortcut

Take the original sixteen-role R35 source Z(z,w), P8. Its finite
Laurent unitarity, center identity, Hermitian jets and scalar-square
C=I_2/2 are frozen. Form integer dilations Z_m(z,w)=Z(z^m,w^m)
on the same marked address lattice with one count. These are
exactly unitary and their directional count forms are m^2 I_2/2
(P9.5–6); address changes are explicitly part of the catalogue.
Use sender m=15 and receiver direct sum (m=7,m=18). The real
pointwise isometric embedding

    L x = (3x/5,4x/5)

retains a full copy of every sender state (L*L=I), and
both target channels' states are retained. Put s=k_x^2+k_y^2.
The exact sender and receiver returns are

    R=(225/2)s I_16, T=diag((49/2)s I_16,(324/2)s I_16).

Then for every k, by 9*49+16*324=25*225,

    L* T L=R,
    L* T^2 L-R^2=4356 s^2 I_16.

In particular all first even-return tensor entries match, not just
one chosen direction. Nevertheless D != 0 at every nonzero k.
Both receiver classes are distinct from the sender and neither
intertwines its directional returns. The first missing recognition
layer has rank 16 for k != 0; the all-return extension has dimension
32 because both target projections of L have rank 16. The actual
R35 reliable velocity disks scale by m (P9.6), giving three
different radii m/sqrt(2) despite exact isometric state retention
and exact first-return recognition. There is no independent clock
rescaling or identification of a material force in this control.

For an invertible encounter, keep the two receiver classes and apply
a real 3/5,4/5 rotation of their complete sixteen-role states. This
is an actual mixing operation relative to those fixed labels, not
a change of notation. Its off-class mass is 2*16*(4/5)^2, its
weighted return loss is exactly (r_18-r_7)^2 times half that
mass, positive for k != 0. Composing it with the two uncoupled
Laurent propagation sources stays exactly unitary, and every
Fourier fibre has identical exchange-mass ledger (both propagation
blocks are unitary). This shows that lossless native interaction
alone still does not force return-correlation maximality.

## P10.6 — Physical selection gate

P10 upgrades the P9 open port condition to two exact recognition
tests, one for isometric transfer including missing channels and
one for reversible interaction on the full joint carrier. The
inherited source preservation theorems supply neither the second
return moment nor the weighted return maximum automatically; the
actual R35 dilation counterexample rules out that shortcut. If an
actual complementary interaction is shown to preserve one
separating return's first and second moment (or attain the
closed-exchange correlation maximum), P9's common causal geometry
follows without fitting a force speed. The next native problem is
to decide which returned comparisons are necessarily retained by
the admitted interaction and what operational address/count
identifications can be made. No universal Lorentzian spacetime,
material force, absolute speed, or empirical experiment is claimed.
The written proofs address arbitrary finite admitted carriers;
the [exact Python verifier](../04-operator-evolution/gpic-return-preservation/verify.py)
and [certificate](../04-operator-evolution/gpic-return-preservation/CERTIFICATE.json)
check concrete rational/Gaussian-rational identities, actual Laurent
source reconstructions, and rejection controls, not physical validation.
