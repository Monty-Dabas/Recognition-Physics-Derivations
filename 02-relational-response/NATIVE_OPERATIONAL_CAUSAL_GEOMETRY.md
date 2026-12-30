# GPIC-P8 — Operational causal cone, all-direction realizability and conformal signature

30 December 2026 IST. Continuation of GPIC-P7 and the earlier native
propagation results R35–R39. This packet derives a Lorentzian
**conformal count geometry** for an existing retained native source,
without an external spacetime metric or a target force. Its main new
source-specific result is the complete two-direction velocity image
and actual compact reliable packet realization in every direction,
not just an axis speed or a continuum symbol.

## 0. Frozen premises and the distinct geometries

* [R35](NATIVE_SIGNED_ENVELOPE_R35.md), [R36](NATIVE_CURVATURE_OBSERVER_R36.md),
  [R37](NATIVE_PACKET_FLIGHT_R37.md), [R38](NATIVE_UNIVERSAL_SIGNAL_CONE_R38.md),
  [R39](NATIVE_ECHO_CLOCK_R39.md) are frozen native source theorems.
  R35 gives the sixteen-role finite Laurent source Z, the complete
  central identity, self-adjoint first count jets and its two actual
  phase branches. R36 gives the response metric, dual count length
  and complete pointwise isometric observer; R37 realizes compact
  packets on a positive axis carrier by a finite corrector; R38
  gives the arbitrary-localized-preparation radial upper bound at
  fixed positive information threshold, including exact faster-front
  controls. R39 provides the conditional native echo readout, not a
  universal physical clock. No earlier proof or source coefficient is
  changed.
* [P7](NATIVE_RECOGNITION_INDUCED_GEOMETRY.md) reconstructs a positive
  response-fibre pairing H from complete admitted marked signed-return
  data, without a supplied H. Its state space is not spacetime. For a
  general source a transport catalogue acting on this acquired fibre
  must still be supplied and must preserve the recovered form in the
  intended regime. We do NOT identify the rank-one anchor P7 carrier
  with the sixteen-role R35 source; R35 has its own earned matching
  pairing. The bridge below uses the same positive-adjoint algebra.
* [P3](NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md) provides a distinct
  continuous affine-seam finite graph linearization; it is a negative
  control against extending the discrete propagation cone to all
  interaction laws.

The event label n is a forward integer count of the R35 source blocks,
not a physical time coordinate. Component address x belongs to Z^2.
Work first with finite preparations and their source norm; the R38
completion and localization contract are unchanged. In expressions
involving real limits we use the already earned native scalar
completion. In particular the algebraic positive roots used below
are not supplied physical scales. Standard finite-dimensional spectral
and quadratic-form identities are used explicitly in the general
symbol comparison; physical Lorentz invariance is not assumed.

## P8.1 — Source characteristic geometry and its exact scalar-square gate

Consider a translation-invariant finite Laurent continuation
U(z)=sum_d U_d z^d with U(1)=I, unitary on unit turn phases in an
admitted positive state pairing H. On a complete P7 carrier H can
be obtained from the two-port return admission; for R35 it is
the inherited native matching form. Its self-adjoint first jets are

    A_i=sum_d d_i U_d,     A(k)=sum_i k_i A_i.

Self-adjointness follows by comparing first-order terms of
U(z)^* U(z)=I under z_i=exp(i epsilon k_i), since the derivative at
zero is i A(k), and is also the exact finite signed count-jet
argument of R35.2. On the address-covector label space define

    C_ij=(1/r) Re tr(A_i A_j),   r=dim(state fibre).

No metric on address or event labels enters this definition. C is
real symmetric PSD since k^T C k=tr(A(k)^2)/r=sum of squared
real eigenvalues/r. It is positive definite exactly if the A_i
are real-linearly independent. It transforms by congruence under
real invertible linear changes of covector coordinates and is
invariant under simultaneous state-space similarity. In particular
the scalar form is independent of a common rescaling of H.

Define a future characteristic covector half-cone via

    tau I-A(k) >=_H 0  <=>  tau >= lambda_max(A(k)).   (P8.1)

This is a consequence of the principal Hermitian pencil; no
assertion about exact finite-support propagation follows from it
alone. Its dual count cone, using the pairing tau T - k dot X,
has section at T=1 equal to the closed convex hull of the joint
expectation velocities

    v_i(u)=g(u,A_i u)/g(u,u),  u!=0.

Proof: for fixed k, the support function of that compact convex
hull is lambda_max(A(k)) by the finite spectral theorem. The
intersection of all supporting half-spaces is the hull; multiplying
by T>=0 gives the stated dual cone. At T=0 all k force X=0.
This construction is convex even if the joint numerical range is
not; it need not be an ellipsoid. No direction normalization on
addresses other than their algebraic duality is needed.

A particularly strong, exactly testable condition is

    A_i A_j+A_j A_i=2 C_ij I for all i,j.             (P8.2)

It is equivalent to A(k)^2=(k^T C k)I for every k, by coefficient
comparison. For positive definite C with at least two address
directions both signs of sqrt(k^T C k) occur equally: for nonzero
k pick a nonzero C-orthogonal l, then A(l) is invertible and
anticommutes with A(k), bijecting the two eigenspaces. It follows
that the characteristic cone dual to (P8.1) is exactly

    T>=0,       X^T C^(-1) X <= T^2.                  (P8.3)

Indeed the support of the ellipsoid X^T C^(-1) X<=1 is
sqrt(k^T C k) by the positive quadratic Cauchy inequality, attained
by X=C k/sqrt(k^T C k). Thus the induced **tangent count signature**
is (1,d), represented by T^2-X^T C^(-1)X. The opposite sign
convention is equivalent. If C loses rank, work on the dual of its
recognizable quotient, not by inverting a singular matrix.
Neither a positive state pairing alone nor the trace C alone forces
(P8.2). E.g. A_1=diag(1,-1), A_2=diag(0,1) have two independent
directions yet the velocity hull is a line segment, not the
ellipsoid reconstructed from their positive trace Gram. Also a
direct sum of a Clifford pair and a slower scaled copy has the same
fastest ellipsoid as the first block but fails the single squared
speed identity on the full carrier. Thus a cone alone does not
select the complete dynamics.

R35 supplies (P8.2) exactly with C=I_2/2. For this source, the
R36 phase-response metric and its dual coincide with the trace and
dual forms just derived from the pencil. The next sections show
that its characteristic cone is also the sharp full operational
cone, a fact that does not follow in general from the pencil.

## P8.2 — Complete velocity image of the actual R35 two-branch source

For native unit turns z_x,z_y use the R35 parameters
r=(1-Re z_x)/2, s=(1-Re z_y)/2 in [0,1], and ell=2(r+s)-rs.
At every regular carrier ell>0 the two distinct phases of Z are
zeta_±=1-ell/2 ± i sqrt(ell(4-ell))/2, each of rank eight.
The exact local phase slopes of the plus phase (R35.4) are

    v_x=(2-s) sin(q_x)/(2 sqrt(ell(4-ell))),
    v_y=(2-r) sin(q_y)/(2 sqrt(ell(4-ell))).            (P8.4)

Here sin(q_i)=Im z_i is merely the signed native turn; no global
phase angle is needed. Minus reverses the slopes. R35 proves
|v|^2<1/2 at every regular carrier and approaches 1/2 as phase
approaches identity along any nonzero direction.

**New full-image theorem.** Every real velocity in the open disk
|v|<1/sqrt(2), including zero, occurs at a regular actual branch
carrier. Boundary velocities occur as limits in every direction.
We prove surjectivity, not merely equality of directional suprema.

For a nonnegative direction e=(e_x,e_y) with |e|=1 introduce
the nonnegative function

    f(r)=2 sqrt(r(1-r))/(2-r),   0<=r<=1.

Then f^2 has derivative 4(2-3r)/(2-r)^3; f increases on [0,2/3],
decreases on [2/3,1], and has maximum 1/sqrt(2). Equation (P8.4)
has vector direction (f(r),f(s)), because its positive common
factor is (2-r)(2-s)/(2 sqrt(ell(4-ell))). For any t in
[0,t_*], t_*=(1/sqrt(2))/max(e_x,e_y), set
f(r)=t e_x, f(s)=t e_y on the increasing inverse branches.
A zero e coordinate is held at its zero phase. Both branches
are continuous; explicitly for p=f(r)^2 their squared inverse
equation is

    (4+p)r^2-4(1+p)r+4p=0,
    r_low,high = [2(1+p) ∓ 2 sqrt(1-2p)]/(4+p).       (P8.5)

At t=t_* at least one of the two coordinates reaches 2/3.
Switch one such maximum coordinate to the decreasing branch
(which coincides at that endpoint), and now decrease t back to
zero, retaining the increasing branch of the other coordinate.
This is a continuous regular-carrier path except for its initial
origin. At the far endpoint the switched coordinate is 1 and
the other is 0, ell=2, v=0. Initially f(r)^2/r ->1 as r->0,
so r/t^2->e_x^2 and s/t^2->e_y^2. Then ell/t^2->2 and the
common factor in (P8.4) times t tends to 1/sqrt(2). Throughout
the path v is a nonnegative scalar times e. The intermediate
value theorem yields every strictly interior radial speed and
zero, regardless of monotonicity of that scalar along the path.
Native turns realizing each r_i have real part 1-2r_i and
imaginary part 2 sqrt(r_i(1-r_i)); their signs can be chosen
independently to realize the original signed direction e.
The inverse path uses no external spatial metric; its dot and
unit direction are a coordinate description of R35's C=I/2
and the disk already selected by it.

This result by itself concerns local phase slopes, not actual
information packets. The next step closes precisely that gap.

## P8.3 — Multidirectional exact finite corrector and localized realizability

Fix any regular R35 carrier (z_x,z_y) and one of its actual
branches zeta. Let P denote that branch's rank-eight cut,
Pbar=I-P, eta=zeta_bar/zeta !=1. Work with integer shifts
S_i f(x)=f(x-e_i), delta_i=S_i-I and normalized Laurent source

    W(S)=zeta^(-1) Z(z_x S_x,z_y S_y),
    U_i=sum_d d_i zeta^(-1) Z_d z_x^d_x z_y^d_y.
    W(1)=P+eta Pbar,      P U_i P=v_i P.               (P8.6)

The last identity follows by differentiating the actual branch
equation locally, as in R37.1 but in both directions, dividing
by i zeta. This uses the actual source eigenprojections; no
additional scalar wave solutions are added.

For any sign of v_i, let a_i=|v_i|, s_i=sign(v_i) with sign(0)=1,
and define the finite comparison average

    E_v=product_(i=x,y) [(1-a_i) I+a_i S_i^(s_i)],
    C_i=Pbar U_i P/(1-eta),
    T=P+C_x delta_x+C_y delta_y.

Since a_i<=1 by R35, all coefficients of E_v are nonnegative
and sum to one, hence its operator norm is at most one. Its jets
are exactly v_i, even for negative velocities. E_v is a finite
estimation device, not a new stochastic or physical source.

**Exact Laurent result.** R=W T-T E_v has zero constant and
first jets because (W(1)-I) C_i=-Pbar U_i P and P U_i P=v_i P.
Consequently

    R=R_xx delta_x^2+R_xy delta_x delta_y+R_yy delta_y^2. (P8.7)

R37.2's finite identity for arbitrary integer Laurent powers
proves the displayed factorization: s^d=1+d(s-1)+(s-1)^2 r_d(s);
apply its two-variable version coefficient by coefficient. This
works for the negative directions and mixed term without any
Taylor remainder approximation.

Keep R37's coefficient masses kappa=m(C_x)+m(C_y),
C_T=1+2 kappa and C_sum=sum m(R_ij). They are finite at every
fixed regular carrier and need not be bounded uniformly through
ell=0. Use R37.3's compact scalar three-box product f_M
(difference bounds 2/M, second or mixed bounds 4/M^2),
F_M=f_M u with u a unit vector in im P, and corrected seed
phi_0=T F_M, M>2 kappa. Then ||phi_0|| >=
(1-2 kappa/M)||F_M||. Put n>=0 and

    m_i(n)=s_i floor(n a_i),   S^m=product S_i^m_i.

Telescoping the actual source and using contraction of E_v gives
||W^n T F_M - T E_v^n F_M|| <=
4 n C_sum ||F_M||/M^2. For each factor of E_v^n, apply R37.4's
finite binomial sum inequality to S_i^(s_i), with mean n a_i
and variance n a_i(1-a_i); the first and second shift differences
of S_i^(-1) have exactly the same norms as for S_i.
Telescoping the product of its two commuting contractions
against the corresponding two signed shifts yields

    ||E_v^n F_M - S^m F_M||/||F_M||
      <= 4/M + 2 n sum_i a_i(1-a_i)/M^2.

Undo the carrier: with A_z f(x)=z_x^(-x_1) z_y^(-x_2) f(x),
u_0=A_z phi_0, the actual source evolution satisfies

    ||Z^n u_0 - zeta^n z^(-m) S^m u_0||/||u_0|| <= eps(n,M),
    eps=(4n C_sum/M^2+C_T[4/M+2n sum_i a_i(1-a_i)/M^2])
           /(1-2 kappa/M).                             (P8.8)

All factors are finite polynomials or unit phases except the
already earned scalar norms; this is an actual finite-event
bound. For zero v the comparison average is identity and the
same estimate holds (with conservative rounding term).

At any fixed carrier use M=L^2, n=L^3 for increasing integer L.
Then eps=O(1/L) and M/n->0. The ideal shifted corrected packet
has support within m(n)+[0,3M-2]^2. Projection to that detector
therefore receives at least 1-eps^2 of the total matching norm.
Both its initial and final radii are o(n), and its achieved
displacement divided by n tends to v, in all signed directions.
For a boundary v choose regular carriers approaching it by P8.2
and take L separately sufficiently large for the corresponding
finite constants and localization errors. This diagonal choice
ensures eps->0 and radius/n->0 without illicit uniformity at
the branch touching point. It is a mathematical construction of
packets for the unchanged source, not evidence from simulating
arbitrarily large n or assuming a continuum wave-packet theorem.

## P8.4 — Operational causal order and conformal signature

Define a reliable velocity v for this source if there are positive
integer block counts n_j->infinity, normalized localized initial
preparations centered at x_j with radius o(n_j) and outside norm
o(1), and detectors in radius o(n_j) around y_j, such that
(y_j-x_j)/n_j->v and the final detector matching fraction has
liminf>=theta for some fixed 0<theta<1. One may choose the same
theta for all velocity constructions, since P8.3's fractions
tend to one. This is an asymptotic fixed-information definition,
not the first mathematically nonzero amplitude of a signal.

R38 excludes any |v|>c_Sigma=1/sqrt(2): otherwise all detector
sites are eventually beyond (c_Sigma+eta)n_j for some eta>0.
P8.2–3 supply every |v|<c_Sigma and every boundary direction,
with the strong localization and detector fraction conditions.
Thus exactly the closed disk is reliably attainable in the above
limit. This is stronger than R38's sharp radial supremum: no
directions or interior speeds are missing.

Taking positive count dilations and translations, the induced
limiting comparison relation is the cone

    C_+={(T,X): T>=0, 2(X_1^2+X_2^2)<=T^2}.          (P8.9)

T is an enlarged event-count label; no physical time is assumed.
At T=0 the only admissible displacement is zero. The cone is
closed under addition by the triangle inequality and has no
nonzero common vector with its negative. Therefore translation
by this cone defines a partial order (reflexive, transitive and
antisymmetric) on the continuum count-label space. This order
describes the forward comparison of reliable signal displacements;
it does not claim that physically concatenating arbitrary packets
without controls automatically realizes all compositions, or
derive irreversibility of the reversible native source. The
inverse source has the same two-sided slope bound and reversed
comparison convention (R39's explicit source reverser).

The null boundary determines a unique indefinite quadratic form
up to a positive scale once the time orientation is marked and
the sign convention is positive on the interior. Proof more
generally for C>0: substitute Y=C^(-1/2)X, so its null directions
are (1,u) with ||u||=1. If a real quadratic form q'=a T^2+
2T b dot Y+Y^T D Y vanishes on every such vector, comparing u
and -u gives b=0; then u^T D u=-a for every unit vector.
Testing coordinate axes and their normalized pair sums forces
D=-a I. Positivity at (1,0) fixes a>0. Thus in the original
coordinates it is a(T^2-X^T C^(-1)X). The argument also works
in one spatial direction with its two null rays. The cone fixes
the conformal metric and its (1,2) signature here, not absolute
duration, length unit, or a general tensor on a physical manifold.

For R35 the selected representative is

    ds_count^2=dT^2-2 dX_1^2-2 dX_2^2.                (P8.10)

In the R36 information-length coordinate Y=sqrt(2)X it becomes
dT^2-|dY|^2. Cone-preserving linear maps preserve the quadratic
form up to scale, by the same null-boundary proof. This is a
count-label conformal symmetry result, NOT a symmetry of the
complete finite Laurent transport or the finite detector
protocol under arbitrary Lorentz boosts. R39 gives a native
echo calibration for this source, without selecting SI rods
or duration. The exact corner witness of R38.7 lies at (n,n)
with relative norm 256^(-n), speed sqrt(2), so the nonzero-
support order at vanishing threshold is strictly different.
No exact microscopic relativistic signal prohibition is inferred.

## P8.5 — Recognition compression: exact cone deficit and recovery

On any complete source satisfying (P8.2), let P be an acquired
orthogonal projection (e.g. with P7's recovered pairing on an
admitted fibre), Q0=I-P. The observed principal symbol on im P
is A_P(k)=P A(k)P. Inserting P+Q0 between the factors yields

    A_P(k)^2 = (k^T C k) P - E(k)^* E(k),
    E(k)=Q0 A(k)P.                                    (P8.11)

No projected evolution is assumed to be the full original
dynamics. This identity is a principal-symbol comparison.
It quantifies the precise positive deficit of the observed squared
speed. Each observed numerical-range velocity is an actual
expectation on a retained vector, so the observed hull lies
inside the full source hull. If all E_i=Q0 A_i P vanish then
the full Clifford identity restricts to the retained subspace,
and any nonzero such invariant subspace with d>=2 has both
branches and the same cone. Conversely equality of the squared
identity for every k implies E_i=0 by testing each axis and
positivity. This is a stronger test than mere equality of fastest
cone, which need not imply full invariance (retain a whole copy
of the original source together with an incomplete extra copy).

The least retained positive extension stable under all A_i is
the finite span of iterated A_{i_j}...A_{i_1} im P, by the
same linear adequacy principle used in P3/AEG. Construction by
successive span additions terminates in finite dimension; it is
minimal by containment in any stable carrier. Every nonzero
such completed subspace recovers the common symbol cone when
the full scalar-square law holds. In R36 the actual complete
pointwise curvature observer is isometric, so it additionally
preserves full operational localization and detector fractions
by R38.7. A compressed observer not having that property cannot
claim its operational cone merely from (P8.11).

## P8.6 — Why this is not yet all-force causal geometry

The RCD/P3 finite graph linearization obeys q''=-Bq, B a positive
mass-normalized weighted Laplacian tensored with the identity
on the common tangent fibre. In the scalar graph case with
B_ij<0 on edges, let two distinct vertices i,j have graph
distance d. For zero initial rate and displacement on j, its
i-component is (cos(t sqrt B))_ij. In the entire power series
B^m_ij=0 for m<d, since no m-step walk with self-loops can
reach i. For m=d all contributing walks are shortest walks,
have sign (-1)^d and strictly positive absolute product.
Hence the first nonzero Taylor coefficient is

    [t^(2d)] (cos(t sqrt B))_ij
       = (-1)^d (B^d)_ij/(2d)! >0.                    (P8.12)

This is nonzero for every sufficiently small t>0 within that
finite model. The affine-seam linear ODE therefore does not
have an exact finite propagation front on its graph, though
large-distance response can be small. For any source seed
at a vertex and distance exterior >=d, the operator tail is
bounded by sum_(m>=d) (|t| sqrt(||B||))^(2m)/(2m)!.
Indeed each earlier term has zero exterior support and the
rest follows by the norm triangle inequality. No uniform
infinite-graph limit, empirical signal threshold or sharp
graph cone is asserted. This negative comparison shows that
the already derived GPIC interaction and recognition metric
do not automatically enforce R35's operational cone.

**Outcome:** R35–R38 now yield a fully attainable oriented
operational count cone and hence a unique conformal Lorentzian
signature with one forward event-count and two spatial count
directions in that specific carrier. The general source-pencil
and recognition deficit results isolate a route to compare
other forces and carriers without fitting their metrics.
A three-dimensional physical space, a single shared metric
for every material field, physical causal time, universal
Lorentz invariance, gravity, and SI speed remain unproved
identifications. All mathematical assumptions (fixed threshold,
actual retained source, completeness, positive pairing, source
catalogue and scalar-square condition) remain typed. The proof
does not add an independent spacetime metric or numerical
physical constant. Finite certificates below corroborate the
identities and negative controls; the infinite-scale conclusions
are from written proofs.

## Reproduction and evidence

The [Python verifier](../04-operator-evolution/gpic-causal-geometry/verify.py) pins all eleven local theorem/source/helper blobs, including the frozen R17 role tags and the archived R35 complete jet matrices. It independently reconstructs the exact Laurent coefficients from the R35 H/K source construction and parity regrouping, checks the full unitary and central identities and compares the two complete first-jet matrices to the unchanged archived R35 certificate. At 24 signed genuinely two-directional rational branch carriers it verifies branch-projector, both first-jet, corrector and full Laurent-factorization identities (not just sampled residual values). It also checks 471 inverse/velocity-ratio cases, 336 compression cases, 334 ordered graph pairs and the rank-five conformal null test. The [frozen certificate](../04-operator-evolution/gpic-causal-geometry/CERTIFICATE.json) records 3,935 exact rational/Gaussian-rational checks and SHA256 `d5be7720e7be09a7aa0d1de4365e31851415e5012d7d4ea64c9a78441fa0404a`. Reproduce with `python3.12 -IB 04-operator-evolution/gpic-causal-geometry/verify.py --check` or `python3.12 -OIB 04-operator-evolution/gpic-causal-geometry/verify.py --check`; the [CI workflow](../.github/workflows/gpic-causal-geometry.yml) runs both. The packet scale checks verify finite symbolic error bounds, not simulations of their enormous event counts. The written proofs—not the finite grid—give surjectivity and the limiting operational cone.
