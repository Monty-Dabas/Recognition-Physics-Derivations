# GPIC-P6 — Complementary response symmetry, realizability and action selection

30 December 2026 IST. Continuation of GPIC-P5. No force is chosen as a
target. We distinguish a lossless source representation from an invariant
physical response functional, and derive a sharp bridge between them.

## 0. Frozen sources and domain

* [Layered Śūnya T1–2a](https://github.com/Monty-Dabas/Publications/blob/e8d02901bf227b20e96e167fe37195ba4b86735d/papers/layered-shunya/THEOREM.md)
  forces minimal complementary capacity for strict response cuts and
  selects a midpoint by the **specified** squared chord cost.
* [SCE-1–3, 7](https://github.com/Monty-Dabas/Publications/blob/e8d02901bf227b20e96e167fe37195ba4b86735d/papers/layered-shunya/shunya-change-equivalence/THEOREM.md)
  supplies signed marked tangent and rational short-cut Cayley inverses.
  Reversal of sign is distinct from complement-label reversal.
* [RCG-5–6](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/cut-recognition-generated-change/THEOREM.md)
  gives exact orthogonal recognition budgets and scale nonselection.
* [SSC-T1,6](https://github.com/Monty-Dabas/Publications/blob/e8d02901bf227b20e96e167fe37195ba4b86735d/papers/layered-shunya/prime-gamma-flux/SHUNYA_SCALE_CORRELATION.md)
  preserves a signed difference under common-mode insertion in its prime
  source, with a quadratic ledger; its negative control already separates
  preservation from cancellation. [SSFT-T2–3,6](https://github.com/Monty-Dabas/Publications/blob/e8d02901bf227b20e96e167fe37195ba4b86735d/papers/layered-shunya/prime-gamma-flux/SHUNYA_SOURCE_FAITHFULNESS.md)
  preserves the original arithmetic source with complementary memory.
  Neither is a theorem of physical scalar-cost invariance under mixing
  independently prepared interaction channels.
* [RCD-T2–4](https://github.com/Monty-Dabas/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/relational-cut-dynamics/THEOREM.md),
  [P5](NATIVE_ACTION_SELECTION.md) give, respectively, the declared
  quadratic residual ledger and its exact converse. Here we investigate
  when complementary recognition can enforce that converse operationally.

The positive finite real comparison fibre E uses its declared metric;
for cut residuals E=Herm(n), with real Hilbert–Schmidt pairing, or the
trace-zero fibre when the hidden trace is constrained. We do not equate
the actual arithmetic source with a material system. A common local
residual cost F:E->R is C^1, even, F(0)=0 as in P5. A physical adoption
of its scalar response, the separation of kinetic and positional costs,
the fibre of allowed source interventions, and units are explicit gates.

## P6.1. Complementary channel reflection: exact geometric preservation,
and the missing response identity

Let positive source weights a_i have total a, mean b=sum a_i X_i/a,
and contrasts v_i=X_i-b. In the normalized channel space define
w_i=sqrt(a_i/a), u_i=sqrt(a_i) X_i. Then P=ww^T extracts the collective
channel (Pu)_i=sqrt(a_i)b. Q=I-P extracts sqrt(a_i)v_i. The complementary
reflection R=P-Q=2P-I is self-adjoint and orthogonal, R^2=I, and yields

    X_i^#=2b-X_i,  b^#=b,  v_i^#=-v_i.

This is a **joint** contrast reflection, not single-cut sign reversal.
Both collective and complementary Hilbert budgets are preserved and
the entire ordered source is recovered by applying R again. With any
common virtual hidden response M=b+h, define S_X(M)=sum a_i F(X_i-M).
Evenness gives the exact identity

    S_(X^#)(b+h)=S_X(b-h).                         (P6.1)

Consequently protection of the full scalar response in this operation,
with the hidden state held fixed, is equivalent to evenness of
S_X around b. Its first odd jet is the signed response defect

    D_X(h)=S_X(b+h)-S_(X^#)(b+h),
    d D_X(0)[h]=-2 <sum a_i grad F(v_i), h>.        (P6.2)

The geometrical ledger and the scalar equality D_X(0)=0 alone hold for
every even F. They give no restriction on this first derivative.
It is the missing *joint response* preservation, not the geometric
involution or a single zero readout, that selects the cost.

For all equal-weight triples in the full linear fibre, the following
are exactly equivalent:
(i) D_X vanishes on a neighborhood of zero;
(ii) dD_X(0)=0;
(iii) F is quadratic with a fixed self-adjoint coefficient;
(iv) the full F residual ledger is invariant under any normalized-channel
orthogonal transform O satisfying Ow=w, for all hidden M and weights.
Indeed (i)->(ii) by differentiation. For the centered triple
(x,y,-x-y), (ii) says g(x)+g(y)=g(x+y), g=grad F. P5.1's continuous
Cauchy argument yields (iii). The latter makes S a quadratic norm
ledger (a possibly indefinite bilinear form); orthogonality of O and
Ow=w imply (iv) by contracting the two channel indices. Reflection
is one such O, proving (iv)->(i). This is an equivalence, not an
assertion that RCG or SSC supplies condition (i) or (ii) for physical F.
For nonnegative F the coefficient is positive semidefinite; strict
positive definiteness gives the unique RCD hidden mean.

There is also a rigorous uniform stability bound in the full fibre.
If ||g(x)+g(y)-g(x+y)||<=epsilon for all x,y, the sequence
2^(-k)g(2^k x) is Cauchy: successive differences are at most
epsilon/2^(k+1). Let its limit be A x. Rescaling the original defect
shows additivity; ||g(x)-Ax||<=epsilon, so A is locally bounded
and hence real-linear. On each compact set the gradients of
4^(-k) F(2^k x) converge uniformly to Ax by the same tail estimate.
Integrating along segments, the limiting function is
<Ax,x>/2 with gradient Ax, so A=A*. Integrating g-Ax along the
unit segment yields |F(x)-<Ax,x>/2|<=epsilon||x||.
If F>=0, scaling x to infinity implies A>=0. This is an all-input
bound; finite or noisy probes alone do not establish its hypothesis.

## P6.2. When is an actual cut ensemble closed under this reflection?

Now X_i=J_i are Hermitian involutions in a common fibre, with identical
rank split. Let M=b be their Hermitian mean, V_i=J_i-M.
Reflection makes K_i=M-V_i. Since J_i^2=I,

    K_i^2-I = -2 {M,V_i}.                          (P6.3)

Thus all reflected states are involutions if and only if
{M,V_i}=0 for every i. In that case V_i^2=I-M^2 is independent of i;
tr V_i=0 (common trace), so K_i has the same trace and rank as J_i.
Conversely any such cut-closed ensemble obeys these two identities.
This is an exact test, not a generic closure property of cuts.
For three mutually orthogonal rank-one-plus cuts in dimension three,
M=-I/3 and V_i has diagonal entries (4/3,-2/3,-2/3) up to permutation;
{M,V_i} is nonzero. Their formally preserved complementary contrast
is not an admissible involution preparation after reflection.

## P6.3. A blind class: true cut-closed contrast ensembles have stationary
means for every even differentiable conjugation-invariant cost

This strengthens the obstruction beyond the single counterexample.
For a cut-closed ensemble of P6.2, each V_i has the same squared
operator B=I-M^2. For an eigenvalue lambda of V_i with 0<|lambda|<1,
the anticommuting M bijects its eigenspace to that for -lambda
(M^2=(1-lambda^2)I there). On the |lambda|=1 spaces M=0; the trace-zero
condition and the preceding pairings force equal multiplicities of +1
and -1. The zero eigenspace has fixed dimension from B. Therefore all
V_i have the same symmetric spectrum, including multiplicities.

Write g=grad F. Unitary covariance of F implies equivariance of g.
The stabilizer of a Hermitian V contains all unitaries on each
eigenspace; hence g(V) acts as a scalar on each eigenspace. Since each
V_i has the same spectrum, these scalar values are shared by the
whole ensemble. Evenness gives g(-V)=-g(V); conjugation of V to -V
using its symmetric spectrum shows the scalar at -lambda is the
negative of the scalar at lambda, with zero at lambda=0. By finite
interpolation there is one real polynomial q with

    g(V_i)=V_i q(B) for all i,
    sum a_i g(V_i)=(sum a_i V_i)q(B)=0.             (P6.4)

The same proof holds for F defined on the trace-zero fibre using its
gradient there. So all physically cut-realizable contrast-reflection
ensembles of this kind are automatically stationary, even for
nonquadratic spectral costs. They cannot discriminate quadratic action.
If F is convex this stationary point is a minimum; strict convexity
makes it unique. The conclusion does not say the full scalar function
S is even off that mean for every such F.

For a trace-constrained counterexample outside this blind class,
take n=4, J_i=2E_ii-I for i=1,2,3, with weights (1,1,2).
The weighted mean is diag(-1/2,-1/2,0,-1).
The contrasts are

    v1=(3/2,-1/2,-1,0), v2=(-1/2,3/2,-1,0),
    v3=(-1/2,-1/2,1,0).

Use F(X)=sqrt(tr X^4) from P5.2. Its binary barycentric minimum
holds for all weights and cuts. Here the fourth traces are
49/8,49/8,9/8, so

    sum a_i grad F(v_i)/(4 sqrt(2))
        = diag(8/21,8/21,8/21,0).

Its traceless projection is diag(2/21,2/21,2/21,-2/7), nonzero.
Therefore even imposing the hidden mean's fixed trace does not rescue
the joint stationarity principle from the failure of binary-only tests.
All input cuts and the tested hidden variation are legitimate; no
physical response measurement is claimed.

## P6.4. Actual cuts suffice in a restricted radial cost class

Let F(X)=f(||X||_HS^2) on Herm(n) (or the trace-zero subspace),
f C^1 on the accessible squared-distance interval, f(0)=0.
On any nontrivial fixed-rank involution orbit with plus rank r
and dimension n, a pair has squared distance
d=8(r-tr(PQ)) for J=2P-I, K=2Q-I. Its maximum
D=8 min(r,n-r) follows from min(r,n-r) mutually orthogonal
exchangeable pairs of plus/minus directions (the intersection
dimension is at least max(0,2r-n)); rotating all the exchangeable
directions continuously and simultaneously realizes every d in [0,D].

For an arbitrary weighted binary preparation, write the arithmetic
mean M=(1-t)J+tK, 0<t<1, with weights (1-t,t).
Its retained contrasts are t(J-K) and -(1-t)(J-K). Direct
differentiation gives

    stationarity at M  <=>  f'(t^2 d)=f'((1-t)^2 d)
    (d>0).                                         (P6.5)

The gradient is in the trace-zero direction, so the equivalence also
holds for a fixed hidden trace. If every such actual weighted binary
preparation is stationary, let p,q>0 with p+q<=sqrt(D).
Use d=(p+q)^2,t=p/(p+q). Then f'(p^2)=f'(q^2).
For any two p in (0,sqrt(D)), choose the same sufficiently small q;
thus f' is constant on (0,D), and by continuity at the endpoints.
Hence f(d)=c d on [0,D]. Conversely this radial quadratic has the
required stationary means, minima for c>=0. Only the accessible range
is selected; other fibres and nonradial costs are not constrained by
this proof. In particular the Schatten-four counterexample is not
radial on the relevant n=4 trace-zero space.

This gives a lower-dimensional operational route to the RCD chord
cost without testing arbitrary virtual Hermitian residuals, but the
radial cost class and the observed binary stationary-mean requirement
are explicit. Neither follows from source geometry alone.

## P6.5. The signed Cayley chart admits all contrast interventions, but
a coordinate change must transport the physical ledger

With a fixed marked cut Z, the entire linear SCE-2 carrier
E_Z={A:A*=-A, ZA=-AZ} maps bijectively to short cuts by
K(A)=(I+A)(I-A)^(-1)Z. Thus arbitrary centered triples and their
joint contrast reflections are actual short-cut preparations in this
chart, unlike affine mixing of the J matrices themselves.
If the physical response is assumed separable as F(A_i-H) in this
linear chart and its first contrast-reflected scalar jet is preserved,
P6.1 applies with no cut-realizability gap. P5's stabilizer argument
then selects a multiple of ||A||_HS^2 in this chart. This is not yet
the original RCD cost F(J_i-M); the hidden response and subtraction
have changed their meaning.

Already on the common oriented real reflection plane, put
Z=diag(1,-1), R=[[0,-1],[1,0]], A=tR. The exact rational map gives

    K(A)=((1-t^2) I+2t R) Z/(1+t^2),
    d=||K(A)-Z||_HS^2=8t^2/(1+t^2),
    ||A||_HS^2=2t^2 = 2 d/(8-d).                  (P6.6)

Thus the chord ledger and the flat Cayley ledger cannot both be
nonzero constant multiples of the same scalar cost on this entire
chart. A scalar cost must be pulled back with the nonlinear map,
not independently made quadratic in every lossless coordinate.
For instance if its chord-linear form is normalized f(d)=d, the
equally small-change-normalized flat Cayley candidate has
f_C(d)=8d/(8-d) for 0<=d<8. Their relative coefficients agree
infinitesimally, not at finite cut separation. The plane pair
potential can be defined using the relative endpoint Cayley chart
(not a common-reference difference between arbitrary A_i); by P5.5
the calibrated rest torque ratio g(d)/g(0)=f'(d)/f'(0) distinguishes
the two candidates exactly:

    chord: 1;     relative-Cayley: (1-d/8)^(-2).   (P6.7)

The candidate Cayley pair cost is only short-branch; its divergence
at d=8 is a precise scope limitation. The rational test uses the
same reference and rest inertia, and does not introduce a new force.

## P6.6. What the preservation law now determines

From the inherited positive comparison geometry one gets a lossless
collective/contrast split and signed reconstruction. From physical
first-jet contrast covariance on the full declared linear residual
fibre one gets quadratic selection, and from P5/RCD with the same
hidden affine response, unitary covariance, positive weights and
separated quadratic kinetic cost one obtains the earlier law

    m_i G_i' = -sum_j kappa_ij [J_i,J_j].

The kinetic first-jet condition can be tested independently on the
linear odd tangent fibre. P6.2–3 explain why cut-only contrast tests
in the affine chart can be blind to action shape. P6.4 and P6.5 give
two alternative, precisely typed routes to test the missing law.
Actual source-refinement losslessness alone cannot choose either the
physical scalar response or its affine coordinate; neither the
arithmetic SSC/SSFT theorems nor SCE/RCG establishes that extra
invariance. No new physical assumption is silently adopted, and no
absolute scales, physical clock, empirical interactions or all-depth RH
closure are inferred. The exact Python controls below are finite
algebraic checks of the identities and counterexamples; the general
results follow from the written proofs.

## Reproduction and certificate

Run `verify.py` in [gpic-complementary-response](../04-operator-evolution/gpic-complementary-response/) with the six named source paths in the [CI workflow](../.github/workflows/gpic-complementary-response.yml). It checks the pinned Git blobs, including local P5. The frozen [certificate](../04-operator-evolution/gpic-complementary-response/CERTIFICATE.json) records 10,559 exact rational checks, 375 weighted ensembles, 343 actual cut triples (294 not closed under contrast reflection), 36 cut-closed spectral ensembles, 504 radial binary cases, and 750 short Cayley preparations. The normal and optimized replays match SHA256 `f958a7be5f80f9c4cfc4438d375e94203f0077dbf2750439d86d8b35251770a7`. These finite controls corroborate algebraic identities; in particular, the continuum stability bound is a written implication, not a finite-sample guarantee.
