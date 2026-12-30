# GPIC-P3 — Adaptive interaction geometry, minimal dynamical sectors and exact response inverse

30 December 2026 IST. Continuation of [GPIC-P2](NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md)
at main 2499a10018b64992cdc06cf620ad92f60913428d. No target force,
gauge group, physical clock, or new constitutive relation is imposed.

## 0. Pinned mathematics-to-physics transfer

The following sources are not interchangeable carriers. The transfer uses
their finite positive linear results on the admitted GPIC-P2 tangent
fibre, not the arithmetic source itself as a physical system.

| Source at exact head | Application here |
|---|---|
| [MPRC-1–2, RKF #14](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/93e2b6934827b4631c0955089db5e0eff5a3442c/calculus/00-recognition-residue/MEANING_PRESERVING_REPRESENTATION_COST.md) (draft; written proofs) | Minimum additional independent coordinates for the *declared all-future linear response*, not energy cost. |
| [URC-4, RKF #15](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/5c68d0486a47deceb52abfe1d1ad64af63433788/calculus/00-recognition-residue/UNIVERSAL_RECOGNITION_CALCULUS.md) and [DEG-1–5](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/5c68d0486a47deceb52abfe1d1ad64af63433788/calculus/04-emk-connection/DYNAMIC_RECOGNITION_GEOMETRY.md) (draft; reported exact replay) | Positive missing-response Gram, compression-after-power vs power-after-compression, two-order inverse. |
| [AEG-1–5, RKF #16](https://github.com/Monty-Dabas/Recognition-Kernel-Framework/blob/9d8bb664d4911aa371d081732b64eadb8802a426/calculus/04-emk-connection/ADAPTIVE_EMK_GEOMETRY.md) (merged; reported exact replay) | Least adaptive closure, joint next-layer rank, two-order reconstruction. |
| [RCG-2–6, Publications #405](https://github.com/Monty-Dabas/Publications/blob/c6d441444e28c83c5060cc1a952d15d643199ab4/papers/cut-recognition-generated-change/THEOREM.md), [ORDC-1–2, #407](https://github.com/Monty-Dabas/Publications/blob/f0a5716d78d15ab781eacee055ed09e8fb12a2a7/papers/observer-response-distinction/THEOREM.md) (unmerged at audit; reported exact replay) | Recognition support and its orientation are not a response magnitude. Distinguish true invariance from observer blindness. |
| [JCR #408](https://github.com/Monty-Dabas/Publications/blob/7b83f249e9c6717b93f24c0febd99f2e01f67141/papers/joint-cut-recognition/THEOREM.md), [NPR #409](https://github.com/Monty-Dabas/Publications/blob/85ee8e462d5b2ee7e74ba03d4f3b8501f778d3bc/papers/native-phase-recognition/THEOREM.md) (unmerged at audit; reported exact replay) | Motivation to retain joint marked phase information and distinguish rank from amplitude. Their arithmetic discriminant, tiny bounds, and scalar conjugacy assumptions are NOT transferred to physics. |

RKF #16 also contains RDT; its typed vector/dual distinction is relevant
to future tensor response, but the cyclic tensor inverse does not apply
automatically to a general multichannel graph. Publications #406 and
#410 use specific infinite arithmetic support, not a property proved for
finite GPIC graphs. USFC #402 remains a separate representation route.
This packet proves its finite transfer directly, with AEG as the
mathematical antecedent; it does not require the draft PRs to merge.
No upstream repo changes or fresh arithmetic-source evaluations.

Let the stationary-hidden RCD reduction and aligned rank-one branch of
GPIC-P2 be supplied. In the acquired positive tangent fibre H=(C^N)
tensor W, use its exact unrestricted linearization

    q'' = -B q,    B = L tensor I_W,
    L = 2 M^(-1/2) K M^(-1/2) >= 0,
    (Tx)_i=x_i u_i, T* T=I_N, P_0=T T*, Q_0=1-P_0.

Here K is the reduced weighted Laplacian, M positive diagonal, u_i marked
unit initial change directions (where available), prime is the inherited
affine seam, * is adjoint. The system is finite, B is fixed self-adjoint.
No nonlinear closure or spatial continuum is inferred. The original
hidden RCD stiffness elimination and the present observation complement
are distinct operations.

## P3.1 — The source selects exactly the missing dynamical directions

For each r>=0 set V_r=span{B^j ran T: 0<=j<=r}, P_r its orthogonal
projection, Q_r=1-P_r, E_r=Q_r B|V_r. Define D_(r+1) as the projection
onto ran E_r and Gamma_r=E_r* E_r.

Then P_(r+1)=P_r+D_(r+1) is the unique least linear retained extension
adequate for B V_r. Its increment is rank Gamma_r. Moreover the stable
space V_inf is the unique least B-invariant linear space containing ran T.

Proof: B V_r splits into its old projection and E_r V_r. Every adequate
extension retains both; their sum is sufficient. The rank identity
follows from ker E_r=ker Gamma_r. Induction gives the word span;
finite dimensionality implies stabilization, with one equal consecutive
dimension sufficient. Self-adjointness makes the complement invariant.
This is AEG-1 specialized to the actual P2 interaction B (no arbitrary
response family or chosen symmetry).

In particular E_0 T=F of P2, Gamma_0 in the marked coordinates is F*F.
Where the complete direction map is accessible, D_(r+1) selects a
subspace, not an arbitrary orthonormal basis. The associated ORDC
commutator obeys [B,P_r]=E_r-E_r*, with the E_r maps extended by zero;
||[B,P_r]||_HS^2=2 tr Gamma_r. Its support supplies an ordered recognition
change by RCG's doubled graph encoding. Neither the graph encoding nor
the rank is the physical interaction amplitude. If only Gamma_r is
known, it specifies the new abstract metric space, not its embedding in H.

Because B is self-adjoint, retaining the subspace V_inf suffices for
all future marked responses, EVEN for arbitrary parent initial
displacement and velocity: the complementary orthogonal components
never feed back to ran T. This does not mean the full parent source is
reconstructed. The minimal complete representation is relative to the
marked output and its all-future linear dynamics.

## P3.2 — First invisible physical-response order and minimal observation cost

Define full marked moment matrices M_k=T* B^k T (M_0=I), distinct from
the inertial matrix M (the subscript denotes a moment). Let
C_r=P_r B|V_r, with T in V_r, and M_k^(r)=T* C_r^k T.

    M_k=M_k^(r)   (0<=k<=2r+1),
    M_(2r+2)-M_(2r+2)^(r)=L_r* L_r,
    L_r=Q_r B^(r+1) T,
    rank(L_r*L_r)=dim V_(r+1)-dim V_r.                     (P3.1)

Proof: powers up to degree r applied to the seed agree; for an odd
degree 2j+1 with j<=r, pair the two equal degree-j vectors across the
single central B, which compresses without loss between them. Even
degrees 2j pair the identical powers directly. At degree r+1 the first
omitted part is Q_r B^(r+1)T, while the old part equals C_r^(r+1)T.
Splitting the squared Gram gives the difference at order 2r+2.
All earlier words are already in V_r, so the image of the new part
is the entire increment. Equality of the full defect matrix is necessary
and sufficient for termination at that depth, not just one diagonal or
one scalar phase reading. The defect is positive by the acquired norm.

With initial q(0)=Tx, q'(0)=0, the marked solution
R(s)x=T* cos(s sqrt(B))T x has an entire power series in s with
R^(2k)(0)=(-1)^k M_k and zero odd derivatives. Thus the depth-r
approximation has the same response derivatives through order 4r+3;
the first possible discrepancy is the matrix at order 4r+4, exactly
L_r*L_r (the sign is positive). The full Taylor coefficient includes
1/(4r+4)!. For r=0 this recovers P2's fourth-order memory term.
This is an affine-seam diagnostic, not a conversion to laboratory time.

For unknown initial parent state q and v, the outputs at s=0 and all
derivatives are equivalent to the sequences T* B^j q, T* B^j v.
The kernel of the complete observation on either state is V_inf^perp.
MPRC's rank bound therefore selects d=dim V_inf independent complex
linear coordinates per initial state; since N already marked, precisely
d-N extra independent coordinates are needed per state. For independent
q and v the counts double, and a complex count corresponds to twice as
many real coordinates. A basis of V_inf containing the marked axes
attains the bound. This is a representation cost, not time, energy
or bit-cost; a nonlinear encoding is outside this result.

## P3.3 — Exact next-bank inverse from source response, no target force

Let K_r=[T,BT,...,B^r T] (column word map) and form the block Hankel

    H_r=(M_(i+j))_(0<=i,j<=r)=K_r* K_r,
    H_r^+=(M_(i+j+1))_(0<=i,j<=r)=K_r* B K_r.

Then dim V_r=rank H_r. On the quotient of the coefficient space by
ker H_r, the form H_r defines the inherited inner product. H_r^+ descends
to this quotient (ker H_r=ker K_r). Its unique representing operator is
isometric to C_r, and its constant-word injection corresponds to T.

Proof: the map [a] -> K_r a is an isometry onto V_r by the first Gram.
The second form then equals the compression of the actual B. This also
proves that data M_0,...,M_(2r+1) determine the compressed interaction
up to a common isometry preserving the marked injection. AEG-5's two
extra orders reconstruct the next adaptive layer, rather than assuming
an arbitrary new generator. Both matrix orders are required in general:
for a seed e1 and positive two-by-two operators
B_a=[[2,1],[1,a]] with a=2 or 3, M_0=1, M_1=2, M_2=5
but M_3=12+a differs. (Indeed B^3_11=2^3+2*2+a.)
This example is an admitted positive matrix, not a claimed inverse RCD
graph realization. The next diagonal cannot be inferred from the
even-order defect alone.

Rank equality rank H_(r+1)=rank H_r certifies the fixed-list terminal
cut on genuine source data. For proposed data, positivity and descent
are necessary; exact physical admissibility still requires RCD graph,
mass, source and pairing checks. Inversion may be ill-conditioned near
rank loss; the theory neither supplies noisy derivative data nor
asserts an experimental error threshold. The coefficient reconstruction
is not the recovery of a unique graph or underlying material system.

## P3.4 — Minimal exact complementary memory, not an arbitrary hidden field

Split the original parent at P_0 using P2 notation
A=T*BT, F=Q_0 BT, C=Q_0 B Q_0 on ran Q_0. Set

    W_mem=span{C^j F x: j>=0, x in C^N}.

Then V_inf=ran T orthogonal_sum W_mem. Indeed the right hand side is
B-invariant: B Tx=T A x+F x, and B h=T F* h+C h for h in W_mem.
Conversely V_inf contains F x (subtract T A x), and for each such h
contains Ch=B h-TF*h, hence every iterated C^j F x. In particular the
P2 exact convolution kernel F* S_C(s) F depends only on W_mem. For
general initial hidden data only its projection to W_mem matters.

Let N_k=F* C^k F. The hidden block Hankel of order r is the Gram of
[F,CF,...,C^r F]. Its rank at stabilization is dim W_mem=d-N.
Any finite self-adjoint hidden realization reproducing all N_k has
dimension at least that rank. The W_mem realization attains the bound,
so no extra arbitrary hidden oscillator is needed in this class.
Equivalently for z>0 the kernel resolvent
F*(z I+C)^(-1)F (C>=0) is reproduced by this realization and its Taylor
series at infinity recovers the moments N_k. This is the response
memory of the cut, not an assertion of dissipative or irreversible
microscopic dynamics. A zero kernel means F=0 by N_0, not absence of
every unobserved state of the full parent.

## P3.5 — New graph-specific exact sector count and spectral phase visibility

Write L=sum_lambda lambda E_lambda for the spectral projections of the
real mass-normalized graph Laplacian L. The distinct eigenvalues are
finite, including zero. Then B has eigenspaces E_lambda tensor I_W.
Define the marked positive spectral weights

    H_lambda=T*(E_lambda tensor I_W)T,
    (H_lambda)_ij=(E_lambda)_ij <u_i,u_j>.

The latter is the entrywise (Hadamard) product of the graph spectral
projection and the source overlap matrix. Direct block multiplication
proves it. By polynomial interpolation over distinct eigenvalues,
E_lambda tensor I_W is a polynomial in B. Hence the least complete
response space is the orthogonal sum over lambda of
ran[(E_lambda tensor I_W)T]. Consequently

    d = sum_lambda rank H_lambda,
    d-N = sum_lambda rank H_lambda - N.                   (P3.2)

This is the source-conditioned *exact number* of independent
complementary amplitudes for the entire linear observable response,
not the rank of just one coupling matrix. The ordinary spectral
weights are positive because they are Grams. The full marked response
is sum_lambda cos(s sqrt(lambda)) H_lambda, including constant
lambda=0. Matched rephasing of the u_i conjugates every H_lambda by
the same diagonal unitary, preserving individual ranks, total count,
and marked cycle products wherever defined. A compressed single A
may not retain all these spectral weights; matching individual initial
spectra or even total dimension does not guarantee equal marked dynamics.
Nothing here requires fitting electromagnetism or gravity.

For a connected stiffness graph with positive masses, ker L has
normalized vector v proportional to (sqrt(m_i)). Thus the zero-mode
Gram H_0=diag(v) [<u_i,u_j>] diag(v) and

    rank H_0 = dim span{u_1,...,u_N}.

The assumption of connectedness matters: use a separate zero vector on
each connected component for disconnected sources. This is a count of
the *marked visible* zero-sector directions. It is not a mass-gap or
mass-generation result. In particular nontrivial nonzero-overlap cycle
phase requires at least a two-dimensional span of source lines and
at least two marked zero-mode directions in a connected graph, whereas
the full unmarked zero eigenspace can be larger.

## P3.6 — Exact controls; what remains to select

Use the four GPIC-P2 cycle fixtures with equal masses, edge stiffness 1,
and their exact marked directions. Compare negative real, nonreal,
coincident and orthogonal-edge controls. The verifier computes the
Hankel ranks directly from rational-complex powers, validates against
independent column-span ranks and exact spectral idempotents of the
cycle, verifies the first missing response order including termination,
reconstructs the terminal generator from the Gram pair, and checks
the separate hidden-memory rank. A positive two-by-two collision tests
the need for the odd moment. A connected three-node path tests the spectral formula, and an unequal-positive-mass path separately tests the Gram inverse without requiring rational eigenvalues. No floating eigensolver or empirical source is used.

| Fixture | Retained rank profile | Hidden dimension | Spectral ranks (in increasing eigenvalue order) |
|---|---|---:|---|
| Cycle, negative real phase | 4, 8 | 4 | 2, 4, 2 |
| Cycle, nonreal phase | 4, 8 | 4 | 2, 4, 2 |
| Cycle, all lines coincident | 4 | 0 | 1, 2, 1 |
| Cycle, orthogonal edge | 4, 8 | 4 | 2, 4, 2 |
| Path, mixed lines | 3, 5, 6 | 3 | 2, 2, 2 |
| Path, all lines coincident | 3 | 0 | 1, 1, 1 |
| Path, unequal masses | 3, 5, 6 | 3 | not evaluated |

The nonreal and negative-real cycles have the same minimal dimensions but
remain phase-distinct by GPIC-P2: rank is not a phase classifier. The mixed path
needs two adaptive steps even though an immediate repair exists; the first
repair is not generally all-future completion. In this example the first
exact misses at the successive depths occur at affine derivative orders
4 and 8.

The [exact certificate](../04-operator-evolution/gpic-adaptive/CERTIFICATE.json)
records fixture-specific counts and rank profiles, and the
[verifier](../04-operator-evolution/gpic-adaptive/verify.py) replays them.
The general results are written proofs. P2 and prior R/MP packets are
not rewritten. A separate CI job checks the immutable P2 and AEG blob
identities and exact arithmetic.

Closed in the admitted finite model: natural least adequate retained
space, exact missing rank and first missed response order, source
moment reconstruction of that space's interaction generator, minimum
hidden dynamical memory and graph-spectral sector count. No new
constitutive assumption beyond P2's stated regime. Still supplied:
actual source network, mass normalization, marked seed data and
physical clock, nonlinear evolution outside the aligned linear tangent
regime, continuum limit and independent physical data. The updated
calculus determines what *must be retained* once the source is fixed;
it does not uniquely select which physical source nature realizes.
