# GPIC-P7 — Recognition-induced metric and least-change connection from signed cut jets

30 December 2026 IST. Continuation of GPIC-P6. The question is whether
a positive geometry can be recovered from the native signed responses
without supplying a metric on their carrier. We obtain a necessary and
sufficient joint source test, reconstruct the metric on the recognition
span, identify its entire unseen freedom, recover phase, and derive a
covariant least-change connection in an explicitly stated response
budget. There is no target force or assumed spacetime metric.

## 0. Frozen antecedents and algebraic data

* [SCE-1–3](https://github.com/Monty-Dabas/Publications/blob/e8d02901bf227b20e96e167fe37195ba4b86735d/papers/layered-shunya/shunya-change-equivalence/THEOREM.md)
  identifies the marked signed change G=VZ of an involution Z, with
  ZGZ=-G; on its acquired positive branch G is anti-adjoint.
* [GPIC-P2](NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md) uses a common
  rank-one-plus reference cut and actual tangent change lines. Its
  phase coupling c_ij is a normalized inner product in an acquired
  positive space. P7 reconstructs that pairing from the two signed
  ports, whenever they are complete and jointly admissible.
* [RCG-1–6](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/cut-recognition-generated-change/THEOREM.md)
  distinguishes lossless recognition from representation normalization.
  [AEG-1–6](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/9d8bb664d4911aa371d081732b64eadb8802a426/calculus/04-emk-connection/ADAPTIVE_EMK_GEOMETRY.md)
  derives the least retained response expansion from a positive joint
  Gram. Here we test and reconstruct a Gram instead of taking the
  carrier's metric as input. AEG's positive source sector is not being
  generalized to arbitrary signed data.
* [R12](OBSERVER_METRIC_FOUNDATION_R12.md) derives an information
  metric from a specified tagged stochastic experiment. P7 is a
  distinct deterministic dual-port reconstruction, with no noise or
  likelihood imported. [P6](NATIVE_COMPLEMENTARY_RESPONSE_SELECTION.md)
  separates geometry from physical cost and from choosing flat
  coordinates.

Let E be a finite real or complex vector space, with **no given inner
product**. Z^2=I is an algebraic reference cut with dim E_+=1, and
E=L direct_sum W, L=im (I+Z)/2, W=im (I-Z)/2 of dimension d.
Choose a nonzero marker e in L (no norm is specified). The given
ordered source consists of algebraic signed jets G_i, i=1,...,m,
satisfying ZG_iZ=-G_i. In the cut splitting

    G_i(e)=a_i in W,     G_i(w)=e b_i(w), w in W,
    G_i=[[0,b_i],[a_i,0]],
    A=[a_1 ... a_m]: F^m -> W, B=[b_1;...;b_m]: W -> F^m.

The rows b_i are sourced reverse responses, **not** computed using
a pre-existing adjoint. They are recoverable from the complete
algebraic G_i. If only outgoing data a_i are available, this theorem
does not apply unchanged. No positivity of G_i or metric is assumed;
the test below decides the existence of a positive form making the
cut a self-adjoint involution and the changes anti-adjoint. Here
dagger denotes ordinary conjugate transpose of coordinate arrays
(the dual pairing), not a supplied inner product on W. The label
space F^m has its ordinary coordinate duality; congruence and rank
tests are independent of any chosen coordinates on W.

## P7.1 — Exact metric admission from ordered signed returns

Define the **intrinsic returned pair matrix**

    Q=-B A,     Q_ij=-b_i(a_j)=-tr(P_+ G_i G_j),
    P_+=(I+Z)/2.                                      (P7.1)

This is computed by algebraic multiplication and trace. Changing
coordinates on E conjugates the operators and leaves Q unchanged.
Changing the anchor marker e to c e changes A to c A, B to c^(-1) B
and also leaves Q unchanged.

**Theorem (complete span).** If rank A=d, the following are equivalent:
(i) there exists a positive definite Hermitian (real symmetric) form
g on E in which Z is self-adjoint and all G_i are anti-adjoint;
(ii) Q is Hermitian positive semidefinite and rank Q=d.
In this case g is unique up to one positive scalar. Normalize
g(e,e)=h>0, which is an arbitrary common unit, not new geometry.

Proof: self-adjointness of Z forces L perpendicular to W. In the
chosen marker and any coordinates on W let g=diag(h,H). Direct block
multiplication of gG_i+G_i^dagger g=0 gives

    A^dagger H=-h B,          h^(-1) A^dagger H A=Q.  (P7.2)

For positive H, Q is Hermitian PSD with kernel ker A, proving
necessity. Conversely ker A subset ker Q from Q=-BA; equal ranks
give equality of the kernels. Define on W by writing x=A u,y=A v,

    g_W(x,y)=h u^dagger Q v.                          (P7.3)

This is independent of both representative coefficients, because
Q is Hermitian and kills ker A. It is positive definite on W.
For every j and w=A v,
g_W(a_j,w)=h (Qv)_j=-h b_j(w), yielding (P7.2). The constructed
form therefore makes all G_i anti-adjoint and Z self-adjoint.
Equation (P7.3) forces every entry of every possible H, proving
uniqueness with h fixed. In particular choose any independent
column bank I of size d; S=A_I is a basis matrix, then

    H=h S^(-dagger) Q_II S^(-1).                      (P7.4)

The exact expression does not involve a fitted metric. If r=0
in a zero-dimensional W the statement has the evident one-line
interpretation. The general noncomplete case is below.

Once admitted, V_i=G_i Z is self-adjoint and anticommutes with Z,
so is an actual tangent to its fixed-rank cut orbit. For each i,
K_i(t)=exp(tG_i)Z and the rational Cayley endpoint of SCE-2 preserve
the involution and are g-self-adjoint on their respective charts.
This follows by ZG_iZ=-G_i and skew-adjointness. No law chooses t
as a physical duration.

## P7.2 — Incomplete observation, exact metric freedom and joint rejection

Put U=im A, r=rank A, possibly r<d. On U the two necessary and
sufficient conditions for a positive admitted form with the restricted
reverse ports b_i|_U are Q=Q^dagger>=0 and rank Q=r, by exactly the
quotient formula (P7.3). The whole E has a compatible positive form
if and only if additionally

    A c=0 implies c^dagger B=0.                       (P7.5)

This is a linear relation-faithfulness gate for the reverse channels.
It can be checked on an algebraic basis of ker A. With A surjective
it already follows from the Hermiticity of Q, since c^dagger Q=0.

Proof: (P7.2) forces (P7.5). Conversely it implies rank B<=r by
rank-nullity applied to B^dagger; rank Q=r implies rank B>=r.
If x=A c belongs to ker B then Qc=0 -> x=0. Thus

    W=U direct_sum N,       N=ker B, dim N=d-r.        (P7.6)

Any positive extension to W is exactly the orthogonal sum of
the recovered g_W|_U and an arbitrary positive form on N: for all
a_i and n in N equation (P7.2) forces g_W(a_i,n)=0. Conversely
this orthogonal sum satisfies (P7.2) on both subspaces and hence
all the original equations. N is invisible to every G_i. This
is a complete parametrization, not an instruction to assign it an
arbitrary metric and treat that metric as measured. If a later cut
or change detects N, the return matrix and rank test are repeated.

Two explicit joint obstructions (in real coordinates) illustrate
why signed scalar balance cannot replace the test.
Take A=I_3 and B=-Q, where Q has diagonal entries 1 and off-diagonal
entries -3/4. Each singleton and each two-label principal Gram is
strictly positive, but Q(1,1,1)^T=-(1/2)(1,1,1)^T. There is no
positive common geometry. The underlying operators still satisfy
ZG_iZ=-G_i and each has negative nonzero individual squared return.
With A=I_2, Q=[[1,1/2],[0,1]] all individual signed returns are
again admissible; the asymmetric joint reading precludes a
Hermitian form. Closer to the recognition barrier, take W=R^2,
A=[e_1,e_1], B rows (-1,0),(-1,1). Q is the all-ones matrix,
rank equals rank A, so U has its positive metric. But c=(1,-1)
violates (P7.5). No positive extension on W has both reverse rows.
An outgoing-only test or a return Gram restricted to U would miss it.

**Metric-free counterexample:** if only A=I_2 is retained then each
of H_1=I_2 and H_2=diag(1,2) admits outgoing data with B=-H_k,
with h=1. Even retaining the individual Q_ii=1 does not fix the
geometry: H_1=I and H_3=[[1,1/2],[1/2,1]] give the same individual
returns but distinct metrics and relative phases. It is the ordered
joint return, not mere completeness of outgoing directions, that
selects the geometry.

Admission uses no new metric as input, but not all algebraic sources
are positively admissible. This is a reconstruction on the rank-one
anchor branch, not a proof that every source of nature obeys its
rank, positivity or full-port retention conditions.

## P7.3 — Relative phase, joint readout sufficiency and source equivalence

For active a_i (Q_ii>0) let u_i=a_i/sqrt(h Q_ii) be unit vectors in
the recovered W geometry. P7.1 gives exactly the prior P2 phase:

    c_ij=g_W(u_i,u_j)=Q_ij/sqrt(Q_ii Q_jj).             (P7.7)

Thus |c|^2=Q_ij Q_ji/(Q_ii Q_jj) and the ordered cycle product of
normalized phases are determined by algebraic returned pairs.
The individual phases depend on the ordered change marking; under
a label rotation of the vectors the corresponding c transforms by
the usual diagonal phase gauge. The result needs the reverse port
as well as outgoing change. It does not identify Q_ii with material
mass, inertial weight, clock or any absolute coupling.

Rank r is the number of independent retained directions; Q
determines the minimal positive realized source up to an
anchor-preserving isometry (and h). More explicitly take two
admitted sources with the same ordered Q and the same h, restrict
both to W=im A. The map

    S(A c)=A_tilde c

is well-defined since the two kernels equal ker Q, bijective and
isometric by (P7.3). It is unique because the a_i span. Map e
to e_tilde on L; then B_tilde S A=-Q=B A, so it intertwines both
ports and all G_i, as well as Z. Conversely any marked
intertwiner of the algebraic sources preserves Q by trace and
induces the corresponding isometry once h is matched. Thus Q
is a complete invariant on the retained, admitted ordered source.
No invisible complement or arbitrary nonpositive source is claimed
to be classified by Q.

For any admitted complete source, the joint commutant of Z and
all G_i consists only of scalar multiples of identity: a commuting
map is block diagonal by Z, scalar z on L, and its W block sends
each a_i to z a_i by the forward commutation. The spanning
condition forces it to equal z I. This proves uniqueness of any
linear isomorphism of ordered source jets after specifying its
action on the anchor. It also explains why independent changes of
basis are not new physical geometries.

## P7.4 — Recognition-dependent metric field, differentiation and
the exact parallel-transport obstruction

Let the algebraic marked full-span data be C^k on a parameter patch,
k>=1, with the strictly positive admission of P7.1 at each point.
The parameter is a comparison label; no physical time is assumed.
Locally choose a fixed ordered independent column subset I, possible
by openness of a nonzero minor, with S=A_I and h=1 in the marked
anchor frame. The recovered metric is C^k by (P7.4). For a partial
derivative put C=S^(-1) partial S. Direct differentiation gives

    partial H=S^(-dagger)(partial Q_II-C^dagger Q_II-Q_II C)S^(-1).
                                                               (P7.8)

Thus metric jets need not be supplied independently. Any other
independent subset gives the same field and derivatives because
(P7.3) is unique. At a loss of rank no such smooth extension is
asserted; P7.2/AEG must first reselect the recognized fibre.

A metric connection in the marked chart is written D=d+Gamma;
metric compatibility says d g=Gamma^dagger g+g Gamma.
Parallelism of every algebraic cut jet additionally requires

    dZ+[Gamma,Z]=0,     dG_i+[Gamma,G_i]=0.             (P7.9)

If (P7.9) holds then dQ=0, by differentiating (P7.1) and cyclicity
of the trace (including the derivative of P_+). Hence a change
in any joint return is a metric-independent obstruction to making
the full ordered source parallel.

Conversely if Q is constant on a patch, the equivalences of
P7.3, using a fixed independent basis S smoothly, produce the
unique marked intertwiner M(s) mapping the source at a fixed point
to the source at s. It is smooth and isometric at fixed h; in an
adapted frame its W block is S(s) S(s0)^(-1) and its anchor block
sends e(s0) to e(s). Then Gamma=-(dM)M^(-1) satisfies (P7.9) and
metric compatibility. This proves a local if-and-only-if on
constant-rank admitted patches, no independent connection needed
in this special parallel case.

If a connection obeys (P7.9), its curvature F=dGamma+Gamma wedge
Gamma commutes with Z and every G_i by D^2 on endomorphisms.
P7.3's scalar commutant means F is scalar. Metric compatibility
makes F skew-adjoint, so in the real case F=0; in the complex case
it is pure imaginary scalar, with zero projective curvature.
The marked connection above has F=0 also in the complex case;
removing the anchor-parallel convention permits a scalar U(1)
connection, not selected by the ordered sources. Nontrivial
projective holonomy on constant-data global patches is not
claimed. In particular no nonzero physical Riemann curvature can
be inferred merely by declaring every complete jet parallel.
One must allow actual variation of the source or additional retained
degrees.

## P7.5 — A covariant recognition least-change connection for
varying admitted sources (a specified variational comparison)

Suppose Q varies. A connection cannot parallelize all jets. We
give a new operational representative, not an assertion of nature's
universal connection. Work in the h=1 marked anchor frame and
fix the anchor parallel and Z parallel. Give each ordered label a
positive comparative weight w_i (equal if the protocol compares
labels equally; these are source/experiment choices, not physical
masses). For each parameter direction choose the metric-compatible
connection coefficient Gamma on W that minimizes

    sum_i w_i g_W(partial a_i+Gamma a_i,
                   partial a_i+Gamma a_i).           (P7.10)

The metric H is already supplied by the theorem, not fitted.
Full-span A ensures a unique minimizer. Indeed take any particular
metric-compatible coefficient Gamma_0, for example
(1/2) H^(-1) partial H in the given coordinates. All candidates
are Gamma_0+K with K^*=-K for the derived H-adjoint. Define
r_i=partial a_i+Gamma_0 a_i, and

    S0=sum_i w_i a_i a_i^*,
    T=sum_i w_i r_i a_i^*.

S0 is positive definite since the a_i span. Vary K by arbitrary
H-skew L, differentiate (P7.10) and use the real Hilbert–Schmidt
pairing in the derived metric. Stationarity means T+K S0 is
self-adjoint. Equivalently

    K S0+S0 K=T^*-T.                                (P7.11)

The equation has a unique skew solution: in an orthonormal
eigenframe of S0 each coefficient is obtained by division by
lambda_i+lambda_j>0. Strict convexity follows from
sum_i w_i ||L a_i||_H^2>0 for nonzero L. The unique solution
does not depend on the auxiliary Gamma_0. With rational real or
Gaussian rational data, (P7.11) is a finite linear system admitting
exact rational solution. The normal equations are real-linear
in each parameter derivative, hence define a connection 1-form.

In any smoothly varying coordinate frame on W, the metric
transforms by congruence, Gamma by the ordinary connection
transformation, and partial a_i+Gamma a_i as a vector. Therefore
(P7.10) is invariant and uniqueness yields covariance of the selected
connection. Under the fixed anchor convention the derivative of
the reverse port follows by differentiating b_i=-a_i^dagger H;
metric compatibility gives the dual negative of the forward
covariant derivative. Thus using both equally retained signed
channels yields the same minimizing equation, not an extra adjoint
assumption. At constant Q, P7.4 gives a marked compatible
coefficient with exactly zero objective, so this least-change
selection reduces to the parallel representative. With varying Q,
the minimum quantifies the remaining source motion, not necessarily
dissipation. Other weights, a different functional or an
unmarked anchor can select a different connection; this variational
comparison is explicit and not deduced solely from the cut identity.

## P7.6 — Exact nonzero recognition curvature from changing returns

For a concrete constructed real rank-one-plus source take W=R^2,
three forward changes a_1=e_1, a_2=e_2, a_3=(x,y)^T, and retain
reverse rows b_1=(-1,0), b_2=(0,-1), b_3=(-x,-y). The coordinate
values are the data, not an externally declared metric. Then

    Q=[[1,0,x],[0,1,y],[x,y,x^2+y^2]], rank Q=2,
    Q=A^T A,          H=I_2 (recovered by the first two columns).

This positive return bank is admitted throughout the plane,
including at a_3=0. The geometry on W is constant, but the ordered
joint responses are changing. Using the equal-label comparison of
P7.5, write the selected coefficient Gamma=omega R, R=[[0,-1],[1,0]].
For a comparison direction the normal equation is simply

    omega=-<partial a_3,R a_3>/(2+x^2+y^2).

In differential form notation this gives

    omega=(y dx-x dy)/(2+x^2+y^2),
    F=domega R= -4/(2+x^2+y^2)^2 R dx wedge dy.        (P7.12)

Here the wedge-square term vanishes, since all coefficients are
multiples of R. The displayed curvature follows by the quotient
rule, and is nonzero at every finite point. It is the curvature
of the **recognized response connection** over the comparison
labels, not the Riemann curvature of a physical spacetime.
The example exhibits a precise distinction: a flat state metric
does not imply a flat least-change transport when actual response
marks move. In this example with weights w_1,w_2,w_3 the same
calculation replaces 2 by c=(w_1+w_2)/w_3 and has curvature
-2c/(c+x^2+y^2)^2; the mathematical protocol is observable,
not universal. No physical material data are substituted.

## P7.7 — Relation to P6 action and physical-law boundary

P7 gives a positive Hermitian geometry (or its strict rejection)
from signed joint source returns, rather than importing a matrix
H. It recovers P2's normalized phase, the full unseen extension
freedom, and a differentiable metric on fixed-rank admitted
patches. On the actual common anchor branch it uses exactly
the available two-port cut jets of SCE/P2, while exposing why
unpaired measurements are inadequate. It does not select an
arbitrary generally indefinite or Lorentzian metric, a spacetime
manifold, clock, calibration h, material mass, independent
likelihood, universal weight or dynamical force. For the P6
quadratic interaction selection the distinct physical first-jet
covariance/variational premise must still hold in the resulting
response geometry. Without complete signed jets there is no
unconditional metric selection. All general implications are
written proofs; the exact finite Python controls test numerical
algebra and negative examples, not experiments.

## Reproduction and evidence

The [verifier](../04-operator-evolution/gpic-recognition-geometry/verify.py) uses the pinned P2 rational-complex matrix helper and an exact reconstruction algorithm: choose one independent source bank, test its positive principal pivots, and check every reverse port against the reconstructed matrix. This is equivalent to the full admission test without requiring an exhaustive principal-minor search on the redundant label bank. Finite control cases also independently check the full Gram by principal minors. The [source-pinned CI](../.github/workflows/gpic-recognition-geometry.yml) replays six frozen theorem/helper inputs and P6 (seven exact blobs in total). The [certificate](../04-operator-evolution/gpic-recognition-geometry/CERTIFICATE.json) records 7,854 exact checks: 72 complete real/complex source cases, 90 incomplete metric-extension cases, 45 real and 16 complex dynamic metric cases, 50 curvature parameter points, 1,200 ordered trace/phase pairs, and 267 least-change coefficient solves. Python 3.12 normal and optimized match SHA256 `c01e1b603fa56b9854516ec99db7b520e5f47d60601bf3288b40fd283eaa8d4c`. Neither the finite controls nor the proof substitutes any physical experimental source.
