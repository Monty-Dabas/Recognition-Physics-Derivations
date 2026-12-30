# GPIC-P4 — Source geometry, nonlinear pair tomography and relative inertia

30 December 2026 IST. Continuation of GPIC-P3 at exact draft head
27c1b4d3fb84d17861e3fdb98697a11a95ae0b9e, stacked without rewriting it.
The question is whether the source graph, relative inertial weights and
phase can be **reconstructed** from the interaction itself, rather than
supplied as parameters fitted to a named physical force.

## 0. Exact source and the latest mathematics audit

- [RCD-T2–T4](https://github.com/Monty-Dabas/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/relational-cut-dynamics/THEOREM.md) (source blob 031de9a841b90dd643bc93e3e60a2ae066ea8f9d), [GPIC-P2](NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md) and [GPIC-P3](NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md) supply the admitted nonlinear stationary-hidden cut action, marked lines, and linear complete marked response.
- [RCG-1–7, Publications #405](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/cut-recognition-generated-change/THEOREM.md) is now merged. In particular RCG-6 separates recognition support from amplitude and retains a scale obstruction. We resolve the **relative** amplitude in this source model, without claiming that the graph lift alone fixes it.
- [AEG/RDT, RKF #16](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/9d8bb664d4911aa371d081732b64eadb8802a426/calculus/04-emk-connection/ADAPTIVE_EMK_GEOMETRY.md) is merged. [RDT](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/9d8bb664d4911aa371d081732b64eadb8802a426/calculus/05-emk-vector-tensor/RECOGNITION_DEPENDENT_TENSORS.md)'s typed distinction motivates preserving the marked comparison and pairing; the actual nonlinear inverse below is proved from RCD, not imported from its identical cyclic tensor-factor decoder.
- [ORDC #407](https://github.com/Monty-Dabas/Publications/blob/f0a5716d78d15ab781eacee055ed09e8fb12a2a7/papers/observer-response-distinction/THEOREM.md) and [JCR #408](https://github.com/Monty-Dabas/Publications/blob/7b83f249e9c6717b93f24c0febd99f2e01f67141/papers/joint-cut-recognition/THEOREM.md) are pinned draft/CI-pending inspirations for distinguishing true absence from observer blindness and for a joint phased comparison. Their arithmetic carrier and RH-related phase bounds are NOT physical inputs. The latest located Publications #410 ARD concerns the specific infinite absolute arithmetic source, not a weight-selection law for this graph, and is not transplanted here.

Use the finite RCD reduced action (stationary original hidden response),
common positive complex comparison fibre C e0 orthogonal_sum W, marked
unit vectors u_i in W retained in a common frame, positive inertial
weights m_i, real symmetric nonnegative effective stiffnesses kappa_ij
for distinct observed vertices. An edge is present iff kappa_ij>0.
Let K be their Laplacian and M=diag(m_i). The coordinate s is the
inherited affine seam, not material time.

For the inverse, response access must be specified. In P4.1–2 we use
GPIC-P3's full marked linear response at alignment. In P4.3–5 we use
independently preparable finite cut configurations with zero initial
cut velocity and accessible radial acceleration in the common calibrated
chart. These are extra **measurement/intervention inputs**, not derived
facts about every physical system. Marks from prior acquisition are
retained across these rest preparations; they are not recomputed from
the deliberately zero current velocities. No autonomous evolution on
fixed marked lines is assumed. All conclusions concern the effective
boundary graph, not the original hidden-component topology.

## P4.1 — Zero-sector recognition determines relative inertia and marked geometry

Set L=2 M^(-1/2) K M^(-1/2), B=L tensor I_W, and
(Tx)_i=x_i u_i as in GPIC-P2. Write c_ij=<u_i,u_j> with the
second slot linear. Let mathcal M_k=T* B^k T. The entire marked
linear response R(s)=T* cos(s sqrt(B)) T determines these moments
through its even derivatives in the inherited common seam coordinate.
In P3.3/5 these moments give the minimal marked-source realization and
its spectral weights. In particular the zero spectral weight is

    Z=T* Pi_ker(B) T.

It can be recovered on the finite seed-preserving minimal realization of
P3 (including any zero eigenvalue therein). Equivalently spectral
interpolation gives the projection using a polynomial equal to 1 at zero
and 0 at every other retained eigenvalue. No full unmarked eigenbasis
is required.

Assume the effective graph is connected. Then ker L is the line spanned
by v_i=sqrt(m_i/m_tot)>0, m_tot=sum_i m_i, by K1=0 and its pair cost.
Consequently

    Z_ij=v_i v_j c_ij,
    p_i=Z_ii=m_i/m_tot,
    c_ij=Z_ij/sqrt(p_i p_j).                            (P4.1)

Proof: the zero projector of B is (vv*) tensor I_W. Compress it by the
actual marked injection T and use ||u_i||=1. Diagonal entries are
strictly positive and sum to 1. Dividing gives every Gram entry, including
nonedge comparisons. Thus the full marked Gram and **relative** inertial
weights are selected from the zero-sector matrix, not only its rank.
It determines the marked directions up to common isometry on their span,
with local rephasing covariance; existence of a Gram factorization is
not a physical choice of reference frame.

**Avoiding circular mass normalization.** The mass-normalized q variables
are convenient mathematically, but need not be observable before the masses
are known. If the prepared seed is the raw displacement y_i=x_i u_i and
the reading is <u_i,y_i>, let D=diag(sqrt(m_i)). Its response matrix is
R_raw(s)=D^(-1) R(s) D, so its zero-sector matrix is
Z_raw=D^(-1) Z D. In particular

    (Z_raw)_ij = p_j c_ij,
    p_i=(Z_raw)_ii,  c_ij=(Z_raw)_ij/p_j.                 (P4.1a)

This determines the same normalized masses and Gram using the raw marked
comparison, without presupposing their normalization. For example, the
zero-sector matrix is the exact Cesaro mean of the complete raw response:
(1/S) integral_0^S R_raw(s) ds tends to Z_raw as S->infinity, since every
nonzero finite frequency has vanishing mean. This is a mathematical
readout limit, not a claim of infinite laboratory observation. The finite
moment reconstruction is another route on exact data; no noise bound or
finite measurement precision is inferred. For c_ij!=0 the first raw
moment is -2(kappa_ij/m_i)c_ij. Hence raw data also yield the relative
interaction strength. A common seam-coordinate unit and known raw
preparation/reading normalization are still required.

This differs from identification of an absolute mass unit. Common
rescaling m_i -> a m_i, kappa_ij -> a kappa_ij leaves L, all cut
equations and the full normalized linear and nonlinear readouts below
unchanged. For disconnected graphs the zero projector is componentwise;
Z_ii gives normalized mass within each component, and Z_ij is zero between
components regardless of overlap. Global component scales and cross-
component comparison phases are not selected by these readings.

On positive edges whose overlap is nonzero, P2/P3 give

    L_ij = mathcal M_1(i,j)/c_ij,
    kappa_ij/m_tot = -(L_ij/2)*sqrt(p_i p_j).

If every distinct pair has a nonzero overlap, the entire effective graph
and its relative stiffnesses are recovered. In that case zero off-diagonal
mathcal M_1(i,j) detects absence of the edge. This implication fails
when c_ij=0.

## P4.2 — Why even complete marked linear dynamics can be insufficient

For all k, mathcal M_k(i,j)=(L^k)_ij c_ij. Thus, with connected
graphs and the normalized masses and common marked Gram known, two
effective sources have identical full marked linear responses iff the
powers of their L matrices agree on all entries with c_ij!=0.
It suffices to compare powers k=0,...,2N-1 for two N-node candidates:
the block-diagonal operator diag(L,L') has dimension 2N, so the
Cayley–Hamilton recurrence propagates equality of each marked difference
at all subsequent orders. This is a pairwise exact equivalence test,
not an algorithm that assumes unique graph realization.

Explicit negative control: four observed labels, four mutually
orthogonal marked lines in W=C^4, equal masses and unit edge stiffness.
Take cycle edges 12,23,34,41 or cycle edges 13,32,24,41, which differ
as labeled graphs. The two L matrices are permutation-similar, and
each is vertex-transitive; the diagonal entries of every power therefore
agree across both. Off-diagonal marked moments vanish since c_ij=0.
Thus all marked linear response matrices, all spectral weights, all
zero-sector masses and all P3 rank diagnostics agree although the
interaction network differs. This negates unconditional source-network
recovery from the projected linear response, even at infinite affine
resolution, without requiring numerical degeneracy. Relabeling only
the graph is a different marked source; the observed labels are held fixed.

We need a different response, not another arbitrary linear
representation of the same record.

## P4.3 — Nonlinear rest probes of the unrestricted parent

Pick ordered pair i!=j, fixed positive real magnitudes r,t with r!=1.
Prepare the actual cut i at y_i=r u_i, j at y_j=z u_j, once for z=0 and
once each z=t,-t,it,-it. Every other cut is kept in the same initial
configuration in all five preparations. Initial G_k=0 for every k.
These are initial states of unrestricted RCD; no dynamics is constrained
to remain on either marked line.

Define the **radial response coefficient** a_i(z) to be the signed
Hilbert–Schmidt projection of the actual acceleration J_i'' on the
known radial tangent D_i=partial_r J_i(r u_i):

    a_i(z) = <D_i,J_i''>_HS / ||D_i||_HS^2,
    ||D_i||_HS^2=8/(1+r^2)^2.

This is an operational scalar projection in the declared pairing.
The normalization follows from P2's rank-one projection metric.
At zero initial G_i the full RCD-T4 generator law gives

    m_i J_i'' = sum_k kappa_ik (J_k-J_i J_k J_i).

Differentiate J_i^2=I to see D_i anticommutes with J_i. Using cyclicity
of trace, <D_i,J_i J_k J_i>=-<D_i,J_k> and
<D_i,J_i>=0. Hence the projection onto this radial tangent is exactly

    a_i(z)=-(1+r^2)^2/(8 m_i) * partial_r V_eff.

This is a direct identity in the unrestricted model at the prepared rest
instant. It does not rely on the P2 constrained chart remaining invariant
along the trajectory. All other incident edges cancel when subtracting
the same prepared background.

Abbreviate rho_ij=kappa_ij/m_i>=0, c=c_ij, q=rho_ij c and
b=rho_ij(1+|c|^2). Let a_0,a_+,a_-,a_{+i},a_{-i} denote the five readings.
Then the exact measured invariants are

    b  = ((a_+ + a_-)/2-a_0)*(1+t^2)/(2 r t^2),
    q_R= ((a_+ - a_-)/2)*(1+t^2)/(2 t (1-r^2)),
    q_I=-((a_{+i}-a_{-i})/2)*(1+t^2)/(2 t (1-r^2)),
    q  = q_R + i q_I.                                   (P4.2)

Proof: the P2 exact pair potential, subtracting its value at z=0
and retaining the r-dependent part, is equivalently its two-variable
mixed difference

    V_ij(r,z)-V_ij(r,0)-V_ij(0,z)
       = -8 kappa_ij[(1+|c|^2)r^2 |z|^2+2 r Re(z c)]
           /[(1+r^2)(1+|z|^2)].

Here V_ij(0,0)=0 and V_ij(0,z) is r-independent. Differentiate at
z=t exp(i phi), use the radial response identity, and subtract a_0:

    a_i(z)-a_0 =
       2 rho_ij/(1+t^2) [
          (1+|c|^2) r t^2+(1-r^2) t Re(exp(i phi)c)].

Opposite signs remove the odd phase term; real and imaginary
quadratures recover its two signed components. Also the average of the
imaginary opposite pair must equal the real opposite-pair average.
This supplies a redundant exact consistency test. No energy-unit
calibration beyond the source seam and cut response is required for
rho. Pair preparations and a common calibrated seam are required.

## P4.4 — Unique nonlinear pair inverse, including exactly invisible phase edges

The source positivity and the acquired comparison metric imply
rho>=0 and |c|<=1. P4.2 then selects the **unique** solution

    if b=0: q must be zero, rho=0, c not measured by this pair;
    if b>0:
        rho=(b+sqrt(b^2-4|q|^2))/2,
        c=q/rho.                                      (P4.3)

The exact admissibility for these local invariants is b>=2|q|>=0.
Proof: for a nonzero edge, b=rho+|q|^2/rho, so rho is a root of
rho^2-b rho+|q|^2=0. The two roots are rho and rho|c|^2.
The smaller-root alternative violates |q/rho|<=1, unless |c|=1
where both coincide. If q=0 and b>0 the larger root is b, yielding
c=0. Conversely the larger root under the inequality yields
rho>=|q| and |c|<=1; any such c is the overlap of two unit lines in
a dimension at least two (in the one-dimensional fibre the additional
constraint |c|=1 is necessary for a positive edge). The zero case
is precisely the missing edge. Thus even a completely invisible
orthogonal pair, q=0, can have b>0 and recover its stiffness/inertia
ratio, unlike pure linear phase response. An inferred nonzero edge
does not imply nonzero overlap.

The inverse depends on a paired response; one even reading alone
does not fix phase and generally does not fix rho. At r=1 the odd
coefficient is identically zero, so the inversion must refuse that
chart preparation. At |c|=1 the root is double and finite errors
may be amplified; the discriminant is exactly rho^2(1-|c|^2)^2.
No uniform stability under noise is asserted. The formula is covariant
under consistent local rephasing: q changes with c while b and rho
are invariant. If quadrature markers cannot be independently prepared,
this phase reconstruction is not established.

## P4.5 — Effective source reconstruction and a complete consistency gate

For every ordered pair, use P4.3 where admitted. The inferred support
requires rho_ij>0 iff rho_ji>0. On edges require c_ji=conj(c_ij).
Reciprocity of the original stiffness gives

    m_j/m_i = rho_ij/rho_ji.

On each connected component the products of these directed ratios
along every closed path must equal 1. Conversely the cycle condition
is sufficient to construct positive m_i unique up to one scale per
component: choose a root mass and propagate along a spanning tree.
Then kappa_ij=m_i rho_ij=m_j rho_ji, uniquely at that scale.
Recover K by its off-diagonal values and zero row sums. The joint
record in the connected case can be calibrated against the mass
ratios of P4.1 and the recovered edge overlaps against its full Gram.
Thus the full effective graph is identifiable by these controlled
responses, even if its entire original marked linear record had
the blindness of P4.2.

For proposed exact local contrast data, a necessary-and-sufficient
admission test for a finite RCD effective network and marked lines
in a declared dimension d_W is as follows:

1. Real/imaginary even averages agree, and each local (b,q)
   satisfies the P4.4 inequality, with b=0 requiring q=0.
2. Decoded positive support is reciprocal; edge overlaps are conjugate
   partners and mass ratios have unit cycle products.
3. The partially specified marked Gram (unit diagonal, decoded edge
   entries and any independently supplied other entries) has a positive
   semidefinite Hermitian completion of rank at most d_W.

Necessity follows from the source definitions and the derived laws.
For sufficiency, choose positive masses by tree propagation; construct
the effective real Laplacian from reciprocal stiffnesses. Every such
graph is an allowed RCD-T3 boundary graph: use direct observed edges,
or independently share one hidden response per positive edge with
two stiffnesses 2 kappa, giving kappa by RCD-T2. Factor the admitted
Gram to obtain unit vectors in W. Then the actual RCD-T4 rest law
reproduces the three normalized invariants and redundant even
average by P4.3; with fixed r,t this reproduces every contrast from
the corresponding common baseline. The sufficiency concerns the
**contrast record** only. Absolute baselines, supplied full linear
moments, or independent hidden measurements impose additional
equations and must be forward-checked, not assumed. If the full
Gram from P4.1 is available, no Gram-completion ambiguity remains.

This is an operational inverse within a specified source class, not an
ontological proof that nature spontaneously chooses this graph. Original
hidden realizations still need not be unique: a direct edge kappa
and the shared hidden pair with both stiffnesses 2 kappa yield
the same reduced action under the stationary condition. Nonstationary
hidden response requires full RCD-T6 dynamics. Common mass/stiffness
rescaling is invisible; a common affine-seam rescaling changes
all inferred rates together. Disconnected components, unknown
physical clock and absolute experimental calibration remain separate
obligations. No spacetime metric, fixed universal coupling constant,
physical mass spectrum or gauge force has been fitted or derived.

## P4.6 — Exact finite verification and next direction

The exact verifier uses actual unrestricted RCD commutators of rational
complex rank-one cuts at rest to compute the five accelerations, rather
than substituting P4.2 as its source. It checks radial metric and
projection identities, all ordered edge/nonedge inverses, relative
inertial ratios with unequal masses, overlap phases (including orthogonal,
negative, complex and coincident), scale invariance, a singular r=1
preparation, the inconsistent cone, exact cycle ratio and Gram controls,
and the distinct labeled orthogonal cycles with identical all-depth
linear records (finite Cayley–Hamilton certificate). It also independently
constructs the mass-normalized zero projection via the orthogonal
complement of the range of B, checking the connected source inverse
and its raw-coordinate version, and reconstructs each effective graph
from its measured reciprocal-ratio record up to overall scale.
The arithmetic library uses rational-complex numbers; rational fixture
square roots are checked exactly. Written proofs establish the general
identities, not these finite counts.

The frozen fixture results contain 1,532 exact checks and 230 direct
rest probes, with both normal and optimized Python producing the same
certificate. The four-vertex mixed complex fixture reconstructs mass
fractions (1/30, 2/15, 3/10, 8/15) and five edges, including one
positive orthogonal edge. The two orthogonal cycles agree for all eight
Cayley–Hamilton test powers; for the differing marked edge, their decoded
rho is exactly 1 versus 0. No physical data were involved.

See [exact replay](../04-operator-evolution/gpic-source-inverse/verify.py),
[certificate](../04-operator-evolution/gpic-source-inverse/CERTIFICATE.json)
and [CI](../.github/workflows/gpic-source-inverse.yml).
Earlier GPIC-P2/P3 and frozen R/MP evidence remain unchanged.

**Next direction:** the above identifies the effective response geometry
when controlled source observations are accessible. The outstanding
generative question is whether the source response action, comparison
access, and calibration themselves follow from a prior intrinsic
selection principle; neither linear recovery nor nonlinear tomography
supplies that principle. A distinguishable empirical counterexample or
validated experiment would be a separate next step.
