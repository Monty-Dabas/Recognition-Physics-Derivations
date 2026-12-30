# GPIC-P2 — Source-selected interaction phase, nonlinear cut torque and complementary dynamical closure

30 December 2026 (IST). Physics derivation continuation of GPIC-P1.
Local parent: 9d725f7c5050ba78a6e1761577411e86425ad4db.
No physical force or gauge group is used as a fitting target.

## 0. Exact source contract

The source action is the already developed [RCD-T2–T4](https://github.com/Parveen117/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/relational-cut-dynamics/THEOREM.md)
(Publications commit fe7fd904a964be308641d2752cb1bcdb9eb5469c, source Git blob
031de9a841b90dd643bc93e3e60a2ae066ea8f9d), with stationary complementary
memory, positive inertial weights m_i, and an admitted finite comparison
fibre. In RCD the original hidden-response stiffness graph yields
K=L_BB-L_BH L_HH^{-1} L_HB; kappa_ij=-K_ij for i!=j.
Thus K is a real weighted Laplacian and the effective interaction is

    V = sum_(i<j) kappa_ij ||J_i-J_j||_HS²,
    A = integral [(1/2) sum_i m_i ||G_i||_HS² - V] ds,
    m_i D_s G_i = -sum_j kappa_ij [J_i,J_j],
    D_s J_i = G_i J_i, G_i=(D_s J_i)J_i.

This interaction law is derived by variation in RCD. We do not select
the numerical stiffnesses, graph, inertial weights or physical clock
by renaming them. RCD-T6 explicitly warns that a dynamic hidden
response at finite inertia does NOT generally remain at its stationary
minimum. All reduced statements here require the RCD-T4 regime.

The related [SGC](https://github.com/Parveen117/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/layered-shunya/GENERATOR_CLOSURE.md)
gives intrinsic change and stationarity; [GPIC-1](https://github.com/Parveen117/Publications/blob/faed7861eb1918828832656f45d41d1c42bd9f71/papers/generative-physics-invariant-change/THEOREM.md)
classifies the Lie algebra when the elementary odd directions are
actually independently selectable; [GPIC-P1](NATIVE_GENERATIVE_PHASE_RECOGNITION.md)
recognizes their relative phase from ordered path comparisons.
Local [R42](NATIVE_PHASE_GENERATOR_R42.md), [R30](NATIVE_DIRECTIONAL_LOOP_INTERACTION_R30.md),
[R13](COMPLEMENT_MEMORY_NOISE_R13.md) and R19/R23 supply the distinction
between complete retained response and its incomplete observer reading.
The present packet extracts phase from the RCD source action and proves
its complementary dynamical closure obstruction, rather than taking
the GPIC pulse graph as an actual physical model.

Use the admitted complex representation of the native matching fibre
V=C e0 direct_sum W, with e0 a unit vector orthogonal to W and a positive
comparison frame. Study the rank-one-plus cut family near the common
aligned cut J0=2 e0 e0^dagger-I. This is a **specified rank/branch
specialization**, not a deduction that every physical cut has rank one.
The coordinate s is the dimensionless affine seam, not physical time.

## 1. GPIC-P2.1 — A source interaction selects its phase from actual retained change directions

For each observed boundary i use the actual nonzero initial relative
generator G_i at the common J0 to define its marked tangent line in W:

    g_i = P_W G_i e0,     u_i=g_i/||g_i||,     ||u_i||=1.

Oddness of G_i relative to J0 makes G_i e0 already belong to W.
The line, and coefficients of other source tangent vectors in the
same comparison frame, are thus available from initial change
data; we do not introduce free edge phases. If g_i=0, it does not
supply a directional line. A marked line must then come from further
source data or remain unselected. The representative phase of u_i
is a local choice, with every resulting cycle product gauge invariant.

Parameterize an admitted local rank-one cut by

    psi_i = (e0+y_i)/sqrt(1+||y_i||²),
    J_i=2 psi_i psi_i^dagger-I,     y_i in W.

The scalar-direction chart y_i=z_i u_i uses the initial source line;
unless it is constrained it need not remain invariant under the
full RCD dynamics. Put c_ij=<u_i,u_j> (pairing linear in the second
slot). The exact RCD pair potential in this chart is

    V_ij = 8 kappa_ij [
       |z_i|²+|z_j|²+|z_i|²|z_j|²(1-|c_ij|²)
       -2 Re(conjugate(z_i) z_j c_ij)
    ] / [(1+|z_i|²)(1+|z_j|²)].                          (P2.1)

Proof: for unit psi_i and psi_j,
||J_i-J_j||_HS²=4||P_i-P_j||_HS²=8(1-|<psi_i,psi_j>|²).
The actual overlap equals (1+conj(z_i)z_j c_ij) divided by the
two normalization factors. Expand the squared modulus and subtract.
This uses RCD's original cost, not a newly chosen phase potential.

Writing z_i=r_i exp(i theta_i), c_ij=|c_ij| exp(i phi_ij) when nonzero,
the phase-dependent contribution of the pair is

    -16 kappa_ij r_i r_j |c_ij| cos(theta_j-theta_i+phi_ij)
      / [(1+r_i²)(1+r_j²)].

At fixed positive radii and kappa_ij |c_ij|>0 its unique minimum
modulo a full turn is theta_j-theta_i=-phi_ij. Hence the preferred
phase is selected by the **actual source overlap**, with strength
selected by the RCD stiffness and radii. When c_ij=0, one radius
is zero or kappa_ij=0, this pair has no such phase selector.
In particular c_ij=0 does not mean the full RCD coupling vanishes.

The same coefficient has an intrinsic polar interpretation: the
overlap map between the two marked tangent lines is the restriction
of Pi_i Pi_j (Pi_i=u_i u_i^dagger). For c_ij!=0 it maps u_j to
c_ij u_i. Its unique unit-modulus part on those lines is
Pi_i Pi_j/|c_ij|; its coefficient is c_ij/|c_ij|. The product on
an oriented closed path has a gauge-invariant phase. This is
a derived relative comparison phase for the supplied source lines,
not an inserted GPIC pulse, not an elementary force.

Under u_i -> exp(i alpha_i)u_i, take z_i->exp(-i alpha_i)z_i;
c_ij changes by exp(i(alpha_j-alpha_i)). The energy, preferred
phase constraint and all oriented cycle products are unchanged.
For a graph of nonzero phase couplings and positive radii, all
pairwise phase minima are jointly realizable iff every cycle
product of c_ij/|c_ij| equals +1. Necessity follows by multiplying
the minimizing phase relations around the loop; sufficiency by
choosing a root phase and following a spanning forest. This is
a minimum-compatibility statement, not evidence that energy-
conserving dynamics relaxes into the minimum. It is strictly
stronger than GPIC-1's real-phase algebra condition (which also
accepts -1 loops). Thus frustrated phase alignment and complex
Lie closure are mathematically different tests.

## 2. GPIC-P2.2 — Exact nonlinear phase-exchange equation in the constrained chart

If the source really confines each rank-one cut to the chart
y_i=z_i u_i with fixed u_i (e.g. supplied constraints), then
substitute this chart into the actual RCD action. Since
||G_i||_HS²=||D_s J_i||_HS², the rank-one projection identity gives

    ||D_s J_i||_HS² = 8 |z_i'|²/(1+|z_i|²)².

Derivation: for normalized psi, tr(P'^2)=2(||psi'||²-
|<psi,psi'>|²). Differentiate P=psi psi^dagger and expand
the trace using the derivative of normalization. In the
one-complex-coordinate normalized chart that difference of
squared norms is |z'|²/(1+|z|²)². J'=2P' yields the factor 8.
Multiplication by the unitary involution J preserves the norm.

The **restricted variational action** is exactly

    L = sum_i 4 m_i [r_i'^2+r_i² theta_i'^2]/(1+r_i²)²
        - sum_(i<j) V_ij.

Use polar coordinates only where r_i>0. The phase momentum and its
Euler–Lagrange law are

    p_i = 8 m_i r_i² theta_i'/(1+r_i²)²,
    p_i' = sum_j 16 kappa_ij r_i r_j |c_ij|
       sin(theta_j-theta_i+phi_ij)/[(1+r_i²)(1+r_j²)].    (P2.2)

The sine expression is interpreted as
Im(conj(z_i) z_j c_ij) times 16 kappa_ij over the denominator,
so no phase chart is needed for a zero contribution. Differentiate
(P2.1) with respect to theta_i and use p_i'=-partial_i V.
Every pair's torque is equal and opposite, since c_ji=conj(c_ij).
Consequently sum_i p_i is conserved on this restricted source model.
The kinetic-plus-potential energy is conserved by the autonomous
Euler–Lagrange law, with the radial equations taken from the same L.
This gives an actual nonlinear interaction equation for the
declared response action and chart, independently of any target
force. It does not assert that an unconfined RCD system obeys
these restricted equations; the next theorem precisely tests that.

## 3. GPIC-P2.3 — Unrestricted linearized cut interaction and the observed phase matrix

Do not assume confinement. At the common aligned J0 let y_i
vary freely in W. The cut tangent is

    delta J_i=2 [[0,y_i^dagger],[y_i,0]],

with norm squared 8||y_i||². This follows by differentiating
the normalized rank-one chart at y=0. The kinetic and potential
quadratics in the actual RCD action are 4 sum m_i||y_i'||² and
8 sum kappa_ij||y_i-y_j||². Equivalently linearize RCD's generator
equation, using oddness of delta J and J_i'=G_i J_i. The exact
linearized parent equation is therefore

    m_i y_i''=-2 sum_j kappa_ij(y_i-y_j).                (P2.3)

Here prime denotes derivative with respect to the selected affine
seam. This is derived at alignment, not asserted nonlinear.

Let q_i=sqrt(m_i)y_i, B=2 M^{-1/2} K M^{-1/2} tensor I_W, so
q''=-Bq, B=B^dagger>=0 from RCD's pair cost. Let T embed marked
scalar amplitudes by (Tx)_i=x_i u_i; T^dagger T=I. Put
P=TT^dagger, Q=I-P, A=T^dagger B T, F=Q B T, C=Q B Q on ran Q.

Then A is exactly the selected compressed response operator:

    A_ii = 2 K_ii / m_i,
    A_ij = -2 kappa_ij c_ij / sqrt(m_i m_j), i!=j.       (P2.4)

It is positive semidefinite as a compression, not a new positivity
theorem about arbitrary physical sources. Every nonzero cross
coefficient is selected by the original stiffness and actual source
overlap; the minus is the Laplacian sign, and c_ij phase is the
polar part of the source comparison. A diagonal rephase gives
the covariance of this matrix. For an independently supplied
bipartite reference-cut split on the marked scalar carrier, the
odd part of A is fixed, and the cut commutator [J_ref,A]/2 is
anti-dagger and odd. On a retained cross-sign edge it has
coefficient +/- A_ij, whose phase modulo real sign is that of
c_ij. This is an algebraic interface to GPIC-1 if its independent
pulse and carrier assumptions are supplied; the RCD equation (P2.3)
does not establish independently controllable edge pulses by
decomposing A into summands. Equal eigenvalues do not imply
equal source overlaps, just as GPIC-P1 proves.

## 4. GPIC-P2.4 — Sharp natural-selection boundary: nontrivial phase needs complementary dynamics

The observed line system closes autonomously for all admissible
linear parent initial data in ran T (with velocity there) iff F=0.
Indeed B is self-adjoint; F=0 is exactly the invariant-subspace
condition and its orthogonal complement is then invariant as well.
Conversely choose q(0)=T e_j, q'(0)=0 to detect a nonzero F column
in the initial hidden acceleration.

For any marked basis amplitude e_j the exact leakage identity is

    ||F e_j||² =
      sum_(i!=j) [4 kappa_ij²/(m_i m_j)] (1-|c_ij|²).     (P2.5)

Proof: the i-block of BT e_j is 2K_ij u_j/sqrt(m_i m_j).
Its component orthogonal to u_i is that scalar times
u_j-u_i c_ij. Its squared norm is 1-|c_ij|². The diagonal
block is parallel to u_j, and distinct node blocks are
orthogonal. Sum the terms.

Thus F=0 iff every pair with kappa_ij>0 has |c_ij|=1, i.e. its
lines coincide by equality in Cauchy–Schwarz. On each connected
component all lines then coincide, c_ij is a pure difference of
local representative phases, and every loop phase is +1.
Therefore **a source-selected nontrivial (including nonreal) cycle
phase cannot live in an autonomous fixed one-line-per-node
compression of the unrestricted linearized RCD system**. A zero
overlap hides the corresponding projected coefficient but retains
the full complementary acceleration. This is not a no-go for
nonlinear dynamics, moving-line readouts or general phase sectors;
it is a sharp obstruction for this specified compression.

An exact retained-memory law is available; one need not invent an
additional force to repair the projection. Set
x=T^dagger q, h=Qq. The parent equation gives

    x''=-A x-F^dagger h,
    h''=-F x-C h.

Use the entire matrix functions on ran Q

    R_C(s)=sum_(k>=0) (-1)^k C^k s^(2k)/(2k)!,
    S_C(s)=sum_(k>=0) (-1)^k C^k s^(2k+1)/(2k+1)!.

The series converge in finite dimension and satisfy
R_C'= -C S_C, S_C'=R_C, R_C(0)=I, S_C(0)=0.
By differentiating the convolution with these identities,
for s>=0 the full hidden response is

    h(s)=R_C(s)h(0)+S_C(s)h'(0)
         -integral_0^s S_C(s-r)F x(r) dr.

Substitute in the first equation:

    x''(s)=-A x(s)-F^dagger[R_C(s)h(0)+S_C(s)h'(0)]
           +integral_0^s F^dagger S_C(s-r)F x(r) dr.     (P2.6)

This is an exact closed observed equation **with the retained
initial complementary record and a source-determined memory
kernel**, equivalent to the parent by the hidden decoder.
No positivity of the oscillatory kernel is claimed. Full energy
E=(||q'||²+q^dagger Bq)/2 is conserved by q''=-Bq;
the observed energy alone need not be conserved.

A local diagnostic independent of long-time integration: for
h(0)=h'(0)=0 and x'(0)=0, the parent gives
x''(0)=-A x(0), but

    x''''(0)=(A²+F^dagger F)x(0).

The naïve observed-only equation gives only A². The first
complementary-memory correction is exactly F^dagger F, equal
to the initial linear term in the convolution kernel expansion.
It is independently reconstructable from complete short-order
response, and positive semidefinite for this finite pair-cost
model. This is the exact finite dynamical distinction to test.

## 5. GPIC-P2.5 — Constructed exact source controls, with no gauge group target

Use four observed cuts on the cycle 12,23,34,41. For each edge
let an independent shared hidden Hermitian response have weights
a=b=2 at its two endpoints (RCD-T2), so kappa=ab/(a+b)=1.
Eliminating the four hidden responses gives precisely
K=2I-Adj(cycle), with equal inertial weights m_i=1. Take the
rank-one-plus branch and W=C². Consider actual initial marked
tangent lines with the following normalized rational coordinates:

    u_1=(1,0),       u_2=(3/5,4/5),
    u_3=(0,1),       u_4=(3/5,-4/5)         [family A]
    u_4=(3/5,4i/5)                           [family B].

They can be realized by initial G_i off-diagonal, for example
choose G_i e0=2u_i and the opposite adjoint block to make G_i
anti-dagger and odd (same initial change norm in both families).
Their initial cut values, initial individual change spectra,
network weights and edge-overlap magnitudes coincide. The
oriented product of actual overlaps c_12 c_23 c_34 c_41 is

    family A: -144/625;   family B: 144 i/625.

Thus real versus nonreal cycle phase emerges from source
directions at fixed equal stiffness, not from fitting groups or
assigning free edge phases. Both families are frustrated for
simultaneous pair minima; the real -1 phase is distinct from
unfrustrated +1. If the independently selectable GPIC elementary
pulse adapter were granted, the induced modulo-sign phase graph
would distinguish the balanced so(4) and unbalanced su(4)
branches. Without that adapter the correct claim is the actual
compressed **interaction phase distinction**, not that RCD
already generates either physical gauge symmetry.

At node 1 the exact leak norm in either model is
4[(1-9/25)+(1-9/25)]=128/25, and at node 3 it is 72/25.
At nodes 2 and 4 it is 4. So there is no autonomous fixed scalar
sector in either model. Compare a control with every u_i=(1,0):
all phases are trivial, F=0, and the marked line sector genuinely
closes. Another control with orthogonal lines on a nonzero edge:
the cross overlap is 0, but (P2.5) gives nonzero leakage.

The [exact independent Python controls](../04-operator-evolution/gpic-phase/verify.py)
exercise the rational Gram/potential/phase torque, Schur reduction,
phase witnesses, projection and leakage matrices, the short-order
memory identity and negative cases. They use Python 3.12 standard
library fractions as an independent finite arithmetic comparison
of the written formulas; they do not replace the native engine or
constitute formal/empirical validation. The [dedicated CI](../.github/workflows/gpic-phase.yml)
runs these controls and the pinned RCD source check. The general
claims rely on the written proofs.

## 6. What has and has not been selected

Closed under the already admitted RCD regime:
- Actual initial change selects tangent lines where the direction
  is nonzero, and the RCD graph reduction selects weights from
  the supplied hidden stiffness network.
- The original cost generates a relative phase term and its
  preferred pair alignment. No target force/group is assumed.
- The restricted nonlinear phase torque and the unrestricted
  linear parent equation are explicit, with a strict distinction.
- The compressed phase coefficient is source-determined, including
  zero-coupling cases, and the missing dynamical channels are
  exactly recognized by a leakage witness and an explicit memory law.
- Equal initial change spectra do not select interaction phase.

Not established: universal physical selection of original source
graph, stiffnesses, initial changes, rank-one branch, constrained
line actuation, or material time; nonstationary hidden RCD response
requires its full dynamics. Neither the occurrence of a nonreal
overlap phase nor its GPIC comparison algebra proves a physical
gauge force. The supplied source actions and comparison space
cannot be deduced from scalar zero alone here. These are the
precise surviving source-selection obligations. No RH, Yang–Mills
mass-gap, or force unification claim. The frozen R1–R46 and MP
registers are unchanged; this is a separate GPIC development.
