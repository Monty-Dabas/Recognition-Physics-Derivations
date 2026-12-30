# GPIC-P5 — Action rigidity, joint completion and dynamic discrimination

30 December 2026 IST. Continuation of merged GPIC-P4 at main
c3f3e804ac038e4b8b2b6508303cb6073e3c5d21.

**Question:** does invariant change, orthogonal recognition and the
existing source inverse select the interaction action itself? We obtain
an exact sufficient and necessary quadratic-selection test in a stated
local cost class, exhibit sharp counterexamples to weaker selection
criteria, and give response probes that distinguish admissible
nonquadratic actions. Neither a named force nor empirical agreement is
used as a selection target.

## 0. Source contract

- [SGC-1–2](https://github.com/Monty-Dabas/Publications/blob/175640a51a5d20e56f7a59cc3df1abd0bcc677dc/papers/layered-shunya/GENERATOR_CLOSURE.md)
  gives the invariant relative generator from the **declared** native
  quadratic cut action and selected seam. It does not derive stationarity
  or the physical clock from scalar zero.
- [RCD-T1–6](https://github.com/Monty-Dabas/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/relational-cut-dynamics/THEOREM.md)
  gives the stationary hidden affine response, exact residual ledger,
  reduced graph action and nonlinear generator law for positive quadratic
  cost. A nonstationary hidden source requires its own dynamics.
- [RCG-5–6](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/cut-recognition-generated-change/THEOREM.md)
  is merged. Its orthogonal chord/rank ledger and exact recognition
  representation scale obstruction distinguish information geometry
  from the magnitude of a physical interaction. [AEG](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/9d8bb664d4911aa371d081732b64eadb8802a426/calculus/04-emk-connection/ADAPTIVE_EMK_GEOMETRY.md)
  supplies the positive joint response geometry. The unmerged
  [JRSR #13](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/5f07511033f7028775628b4341694d176a79dc83/calculus/00-recognition-residue/JOINT_STRUCTURAL_RECONSTRUCTION.md)
  motivates testing joint closure rather than separate marginal tests;
  its linear compatibility theorem is not asserted to imply the
  physical ternary condition below.
- [GPIC-P2](NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md),
  [GPIC-P3](NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md) and
  [GPIC-P4](NATIVE_INTERACTION_SOURCE_INVERSE.md) give the phase,
  marked linear response and nonlinear rest-probe inverse of the
  **specified RCD action**. P5 tests the action behind that inverse.

Work in the acquired finite positive comparison fibre in a common
metric-compatible frame, with Hermitian involution cuts J_i, fixed
rank, anti-Hermitian relative generator G_i=J_i' J_i, and affine
dimensionless seam s. Use the real Hilbert–Schmidt pairing. Positive
source coefficients are not deduced from zero. The candidate classes
and exact interventions are declared in each section.

## P5.1 — A joint three-source criterion exactly characterizes quadratic response cost

Let E be a finite-dimensional real positive comparison space (e.g. the
Hermitian residual space of RCD). Consider a common local residual cost
F:E->R that is continuously differentiable, even, F(0)=0; assume
positivity where needed. A source with residual values X_i and positive
weights a_i has hidden-response cost

    S(M)=sum_i a_i F(X_i-M).

The following three statements are equivalent:

(A) For every x,y in E, the equal-weight source triple
    (x,y,-x-y) has stationary hidden response M=0.
(B) F(x)=1/2 <x,A x> for one fixed self-adjoint real-linear A.
(C) Exact weighted affine completion and residual ledger hold for all
    finite families with positive weights:

    S(M)=S(Mbar)+a_tot F(M-Mbar),
    Mbar=sum_i a_i X_i/a_tot, a_tot=sum_i a_i.            (P5.1)

No convexity is required for the equivalence; if F is positive definite,
A is positive definite, and Mbar is the unique minimum. If F is
nonnegative but degenerate, Mbar is a minimum with a flat kernel.

**Proof A -> B.** Write g=grad F in the declared pairing. Evenness makes
g odd and g(0)=0. Stationarity at M=0 says
g(x)+g(y)+g(-x-y)=0, hence g(x+y)=g(x)+g(y).
Continuity extends rational homogeneity to real homogeneity, so g=A x
for a real-linear A. Integrate along tx:

    F(x)=integral_0^1 <g(tx),x> dt = 1/2 <Ax,x>.

Its gradient is (A+A*)x/2; comparing with Ax gives A=A*.
**Proof B -> C.** Expand at Mbar; the cross term cancels because
sum a_i(X_i-Mbar)=0. Evenness gives the displayed residual.
**Proof C -> A.** Use the triple with Mbar=0 and differentiate at zero.
In particular even a full equal-weight **binary residual ledger**
for all X,Y,M suffices: X=x,Y=-x,M=y gives the parallelogram
F(x+y)+F(x-y)=2F(x)+2F(y). Differentiating in x and setting
x=(u+v)/2,y=(u-v)/2 yields the midpoint identity for g; g(0)=0
then implies additivity, proving B.

Thus requiring the actual response to pass the ternary stationary
mean test on the **whole declared linear residual fibre** is a sharp
quadratic-selection principle. The stronger exact binary ledger of RCD
is equivalent within this class. We use RCD's already specified ledger
as a conditional converse, not as an independent derivation of its
own premise. That natural sources satisfy the full-fibre ternary test
has not been proved by RCG, AEG or JRSR. Tests restricted to a finite
list of involution triples need not imply the full functional identity.

## P5.2 — Binary minimum completion alone does not select the action

Even if every binary weighted source has its arithmetic barycenter as
a global minimum, a nonquadratic residual cost is possible. On Hermitian
matrices, consider

    F_4(X)=sqrt(tr(X^4))=||X||_4^2,                      (P5.2)

the square of the Schatten-four norm. For Hermitian X,Y, its norm
triangle follows directly from
||XY||_HS^2=tr(X^2 Y^2)<=||X^2||_HS||Y^2||_HS and the expansion
of (X+Y)^2; hence ||X+Y||_4^2=||(X+Y)^2||_HS
<= (||X||_4+||Y||_4)^2. F_4 is even, nonnegative, unitarily invariant
and C^1, including zero (its gradient elsewhere is
2 X^3/sqrt(tr X^4), homogeneous of degree one and continuous at zero).
For any norm square and positive a,b,

    a ||X-M||^2+b ||Y-M||^2
      >= ab/(a+b) (||X-M||+||Y-M||)^2
      >= ab/(a+b) ||X-Y||^2.

The arithmetic barycenter attains both equalities by collinearity.
Thus the binary minimizing readout and its effective weight formula
can agree with the RCD form, although the actual residual functional is
not Hilbert quadratic: for diagonal E_11,E_22, F_4(E_11±E_22)=sqrt(2)
whereas F_4(E_11)=F_4(E_22)=1.

The first joint failure is visible in the original admissible cut type.
Take three rank-one-plus cuts J_i=2 E_ii-I_3, i=1,2,3, in one
common comparison fibre. At their equal-weight mean Mbar=-I_3/3
the residual X_i=J_i-Mbar has diagonal 4/3 at index i and -2/3
elsewhere. Their tr X_i^4 all equal 32/9, while

    sum_i X_i^3=(16/9) I_3 !=0.

Hence grad_M S(Mbar)=-2 sum_i X_i^3/sqrt(32/9) !=0.
The proposed common hidden arithmetic mean is not even stationary.
The RCD hidden Hermitian response is unrestricted, so this is a legitimate
direction of variation (an imposed trace constraint would be another
model). The example is an exact algebraic response discrepancy, not an
experimental measurement. It shows why binary minimum completion or
a marginal two-cut comparison cannot establish the quadratic joint law.

## P5.3 — Which quadratic form? Symmetry plus the joint criterion

Apply P5.1 on the real space Herm(n), n>=2. If F is invariant under
simultaneous unitary conjugation then its quadratic form restricts on
diagonal matrices to a permutation-invariant quadratic expression.
Represent it by a symmetric matrix with one diagonal coefficient and
one common off-diagonal coefficient. By diagonalization this gives

    F(X)=a ||X-(tr X/n) I||_HS^2 + b (tr X)^2/n.           (P5.3)

Conversely each such expression is conjugation invariant. If F is
nonnegative then a,b>=0 (test traceless and scalar matrices), positive
definiteness iff both are positive. This uses only spectral
diagonalization and the quadratic rigidity, not an irreducibility claim
for the whole Hermitian space. The two coefficients need not agree.
For fixed-rank cuts their difference is traceless, so the visible pair
cost is precisely a ||J_i-J_j||^2. For an unconstrained hidden
quadratic response with boundaries of common trace and positive
coefficients, the mean has that same trace. The trace coefficient cannot
be obtained from the equal-trace stationary boundary cost alone.
In dimension one, only the scalar term exists. Invariance under all
real isometries of the supplied Hilbert–Schmidt residual space would
additionally force a=b, but such full isometry symmetry is stronger than
unitary cut covariance.

For the kinetic residual space at fixed nontrivial cut J (both signs
present), the odd anti-Hermitian matrices have off-diagonal form
G=[[0,-Z*],[Z,0]]. If the P5.1 ternary condition is required for the
**virtual relative-change residual cost** in this linear space, its
quadratic form is selected. Conjugation by the stabilizer
U(rank+) x U(rank-) acts by independent unitary left/right rotations
of Z. Row and column phase signs eliminate cross terms between distinct
entries; a quarter phase rotation makes real and imaginary coefficients
equal and removes their mixed term; row/column permutations make all
diagonal coefficients identical. Thus the quadratic cost is a multiple
of ||Z||_F^2=||G||_HS^2/2. This is a conditional selection on the
linear odd tangent fibre (not a proof that independently preparable
physical velocities have such a common stationary barycenter).

Together P5.1–3 recover the **form** of the RCD separated kinetic and
hidden residual cost when the relevant two full-fibre ternary (or
equivalent exact residual ledger) conditions and frame symmetries hold.
Graph topology, edge weights, absolute mass, seam calibration, and
absence of cross-sector velocity couplings remain independent structure.
In particular no law of nature is uniquely selected outside the
separated local-cost class just by the result above.

## P5.4 — Strong action nonselection: even the free invariant generator,
orthogonal sector additivity and aligned linear response can agree

Consider a distinct admissible family on the same finite fixed-rank
cut carrier with m_i>0, kappa_ij>=0 and alpha,eta>=0:

    L_(alpha,eta) = sum_i [-m_i/2 tr(G_i^2)
                            + m_i alpha/4 tr(G_i^4)]
                      - sum_(i<j) kappa_ij [
                           tr(D_ij^2)+2 eta tr(D_ij^4)],
    D_ij=J_i-J_j.                                      (P5.4)

These are effective boundary actions, with no independently moving
hidden field; the alpha=eta=0 member is RCD-T4. For nonzero parameters
the cost is a candidate alternative, not the original RCD residual
ledger. It does not alter the mathematical SGC/RCG definition of
chord cost; it tests whether *physical adoption* of that cost is forced
by the shared symmetries and dynamical constraints.

The family is unitary covariant, time/seam-reversal symmetric,
nonnegative in kinetic and potential energies, has the same potential
alignment minima and exact additive costs on matched orthogonal direct
sum sectors (trace powers add). Its stationarity equations are

    P_i = m_i (G_i-alpha G_i^3),
    P_i' = sum_j kappa_ij [J_i,D_ij+4 eta D_ij^3],
    J_i'=G_i J_i.                                      (P5.5)

Proof: vary using RCD's endpoint-fixed generator
delta G=[X,G]+X'-JX'J. P_i is the gradient in the real HS pairing;
it commutes with G_i and is odd relative to J_i. Hence
delta kinetic = 2 <P_i,X'>. The potential gradient in J_i of one
pair is 2 kappa (D+4 eta D^3); cyclicity in
delta J_i=[X_i,J_i] gives the displayed generator equation by
integration by parts. P_i and its derivative are skew; because D
is Hermitian the commutator on the right is odd relative to J_i.
Indeed for every Hermitian S, {J,[J,S]}=0. Pointwise
{J_i,P_i'}=0 and {J_i',P_i}=0 since P_i commutes with G_i;
the constraint is compatible. The polynomial P_i/m_i is invertible
on the skew-Hermitian fibre by the spectral monotone scalar map
u -> u+alpha u^3, with G=iH, H Hermitian. Its inverse respects oddness
and the same eigenbasis.

For free motion P_i'=0 iff G_i'=0: conserved polynomial momentum
implies conserved G_i by injectivity. Thus every alpha has exactly
SGC's free invariant-change and exponential trajectory law, not only
its free quadratic member. For interacting pairs, the forces in P_i'
sum to zero (pair sum is [D,D+4 eta D^3]=0), hence sum P_i is
conserved. For the autonomous action the conserved energy is
sum_i [m_i/2 ||G_i||^2+3 m_i alpha/4 tr(G_i^4)] plus the displayed
potential; it follows from the Legendre identity in the relative
generator, or direct differentiation using (P5.5). At alignment
with zero initial G, the cubic momentum/torque corrections do not
affect the linearized P2/P3 dynamics. The family therefore preserves
all of the stated free and linear dynamical properties, and even
orthogonal direct-sum additivity, without selecting alpha=eta=0.
P4's five-rest-probe inverse is valid for its original RCD action;
it is not claimed unchanged across this larger family.

## P5.5 — An exact action-class discriminator without a named force

Use RCD-T5's common oriented two-dimensional reflection plane
J(theta)=[[cos theta,sin theta],[sin theta,-cos theta]],
R=[[0,-1],[1,0]], G=omega R, omega=theta'. The common-plane
subsystem is invariant for (P5.5), because the right-hand side is
a multiple of R and all momentum maps are invertible. For
d_ij=tr(D_ij^2)=4(1-cos(theta_i-theta_j)), one has
D_ij^2=(d_ij/2)I, so (P5.5) becomes

    m_i(1+3 alpha omega_i^2) theta_i''
      = -2 sum_j kappa_ij(1+2 eta d_ij) sin(theta_i-theta_j).
                                                             (P5.6)

This is an exact nonlinear equation, not a Taylor approximation.
It separates resting potential shape from moving inertial shape.

**Potential test.** For a pair, prepare theta_i=0 and
theta_j=+delta or -delta, with zero initial omega_i and other
background states held fixed. Let a_+,a_- be the respective angular
accelerations of i. For 0<delta<pi let d=4(1-cos delta):

    g(d)=(a_+-a_-)/(4 sin delta)
         =(kappa_ij/m_i)(1+2 eta d).

Hence two different admitted chord distances d1!=d2 and their
nonzero response strengths g1,g2 determine

    rho=(d2*g1-d1*g2)/(d2-d1),
    eta=(g2-g1)/(2 rho (d2-d1)), rho=kappa_ij/m_i>0.       (P5.7)

A zero or negative rho, incompatible distances, or eta<0 refuses
this nonnegative parameter class (not every possible physical action).
For a general pair action kappa f(d), with C^1 potential f and
the same rest inertia, g(d)=rho f'(d). Thus a complete calibrated
rest response over distances 0<d<8, with f(0)=0 and f'(0)>0,
determines f(d)/f'(0) by integration of g(d)/g(0). The overall
factor remains inseparable from rho; finitely many measurements
cannot uniquely identify an arbitrary continuous shape. This exact
identity is a broader potential inverse on the common plane, not a
new assumption that nature is described by the quartic family.

**Kinetic test.** Keep a configuration whose total torque on i is
nonzero; change only its initial angular rate from 0 to a nonzero
omega. The two instantaneous accelerations, in the same calibrated
affine coordinate, obey

    alpha=[a(0)/a(omega)-1]/(3 omega^2).                 (P5.8)

The torque is identical because the candidate action separates
position from kinetic terms; no force strength need be independently
known. A vanishing torque cannot identify alpha this way. More
general smooth scalar kinetic laws on the plane give the ratio of
the momentum derivative at omega and at zero, whenever nonzero and
the same configuration is prepared. Independent controlled initial
rates and a common ordered comparison frame are extra observation
requirements, not consequences of the invariant generator.

These tests discriminate the action class that the earlier P4
inverse had to presume. Even exact agreement at two chord distances
and one rate fixes alpha=eta=0 only *within* this parameter family;
outside it, all-distance/all-rate data and structural assumptions
are needed. No force or observed data has been substituted.

## P5.6 — Exact controls and boundary

The verifier uses standard-library exact rational matrices, including
actual Hermitian cut triples, four-input parallelogram and weighted
residual identities on a positive unitarily invariant quadratic form
with unequal trace/traceless scales; the nonquadratic Schatten-four
binary/ternary negative witness; exact free polynomial momentum,
cut commutator and nonquadratic energy identities; common-plane
rest/velocity tomography with rational cosine/sine (no floating
angles), action-parameter separation, and degenerate zero-torque,
zero-rate and inadmissible data controls. Additionally, exact fourth-degree
polynomial directional-derivative stencils test the momentum and
potential variation on a complex Hermitian cut pair independently of
the displayed variational formulas. A rational square-root
representation or cleared radical identities are used in the
Schatten counterexample; no numerical minimum search. All source
fixtures are mathematical controls, not new physical observations.

The frozen normal and optimized Python 3.12 replays agree on 6,400
exact checks, 300 weighted ledger cases, 75 binary norm-square controls
and 18 nonlinear action scenarios. All are finite mathematical checks.

The [exact verifier](../04-operator-evolution/gpic-action-selection/verify.py)
and [certificate](../04-operator-evolution/gpic-action-selection/CERTIFICATE.json)
are independently replayed in the pinned-source
[dedicated CI](../.github/workflows/gpic-action-selection.yml).
Previous R/MP and GPIC-P2/P3/P4 evidence remains frozen.

**Closed:** exact necessary-and-sufficient full-fibre quadratic-action
criterion, binary insufficiency even on legitimate cut triple, symmetry
classification and sharp free/linear action ambiguity. Two calibrated
rest chords and one nonzero-rate torque comparison identify the
constructed two-parameter action family where admitted.

**Open:** whether physical sources satisfy full-fibre joint stationary
completion, kinetic separability, the acquired comparison norm,
source activation, continuum and clock calibration. The exact
conditional criterion is not a derivation of the physical law from
scalar zero. A source response test is now specified that can separate
the alternatives, instead of assuming the desired action.
