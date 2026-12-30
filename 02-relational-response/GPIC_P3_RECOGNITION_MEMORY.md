# Minimum dynamical memory

**GPIC-P3 supplement · 30 December 2026**

For either four-node family of GPIC-P2, exactly **four extra complex configuration coordinates** are necessary and sufficient for the complete fixed marked response. The proof below gives a nonzero determinant before any spectral count is used. The independent spectral decomposition gives the same answer.

| What must be retained | Total | Already read | Extra |
|:---|---:|---:|---:|
| Configuration, fixed lines | 8 | 4 | 4 |
| Independent velocity, fixed lines | 8 | 4 | 4 |
| Full initial state, fixed lines | 16 | 8 | 8 |
| Full initial state, tracking example in §6 | 15 | 8 | 7 |

All dimensions are complex. The last two rows count records sufficient to predict every marked output on an interval, with the initial reading and its derivative available. The tracking example keeps the same graph, initial observer lines and initial observer velocities. A single reference solution then disappears from the entire measured history.

## 1. Source and scope

Use [GPIC-P2 §§3–5, merge #35](https://github.com/Monty-Dabas/Recognition-Physics-Derivations/blob/2499a10018b64992cdc06cf620ad92f60913428d/02-relational-response/NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md). In the stationary hidden-response regime of [RCD-T2–T4](https://github.com/Monty-Dabas/Publications/blob/fe7fd904a964be308641d2752cb1bcdb9eb5469c/papers/relational-cut-dynamics/THEOREM.md), linearize at the aligned rank-one cut. The inherited equation in mass coordinates is

$$
q''=-Bq,\qquad B=L\otimes I_W,\qquad L=2M^{-1/2}KM^{-1/2}.
$$

Here $K$ is the effective Laplacian of any finite undirected graph with nonnegative edge weights, $M$ is positive diagonal, and $W$ is the finite complex tangent fibre. Each node supplies a marked unit vector $u_i$. Set $(Tx)_i=x_i u_i$ and $P=TT^*$, so $T^*T=I_n$. Primes refer to the affine seam $s$. For fixed lines the readout is $T^*q$.

[GPIC-P3, merge #36](https://github.com/Monty-Dabas/Recognition-Physics-Derivations/blob/47167997d36cd287ab16d7338e79849bbefc1089/02-relational-response/NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md) already proves the fixed invariant hull and spectral formula. This supplement rederives them, gives independent witnesses, sharp graph bounds, a local-completion criterion and a moving-observer extension. The choice of observer schedule is explicit. No physical force, nonlinear closure, physical clock or irreversible loss is inferred.

## 2. Four nodes, two independent proofs

With two legs of stiffness 2 per edge, stationary elimination gives $2\cdot2/(2+2)=1$. For the unit-mass cycle $12,23,34,41$, $L=4I-2\,\mathrm{Adj}$ and $W=\mathbb C^2$. Write $a=3/5$, $b=4/5$ and

$$
u_1=(1,0)^t,\quad u_2=(a,b)^t,\quad u_3=(0,1)^t,\quad u_4=(a,bz)^t.
$$

The values $z=-1,i$ give families A and B. The ordered overlap product is $a^2 b^2 z$. Its phase distinguishes the sources even when their dimensions agree.

### Proof I. A full complementary determinant

Take $v_i=(-\overline{u_{i2}},\overline{u_{i1}})^t$ and $(Dh)_i=h_i v_i$. Then $[T,D]$ is unitary. Write $F=D^*BT$ for P2's leakage in these coordinates. An edge contributes $-2\det[u_i,u_j]$. In the order $(1,3,2,4)$,

$$
F=\begin{pmatrix}0&H\\-H^t&0\end{pmatrix},\qquad
H=-2\begin{pmatrix}b&bz\\-a&-a\end{pmatrix}.
$$

The transpose here is ordinary, since determinants alternate even for complex columns. Thus $\det F=16a^2b^2(z-1)^2$, equal to $9216/625$ and $-4608i/625$, respectively. In the unitary basis the columns $[T,BT]$ have diagonal blocks $I,F$ and upper right block $T^*BT$. Their rank is eight. Every invariant space containing the four marks contains all eight columns. The original eight-dimensional space attains this bound. Section 3 proves minimality even for alternative linear response records.

### Proof II. A direct count in each eigenspace

The normalized constant and alternating vectors $(1,1,1,1)^t/2$ and $(1,-1,1,-1)^t/2$ have eigenvalues $0,8$. In either projection the marked images span a copy of $W$, since $u_1,u_3$ are independent and every graph entry is nonzero. The remaining eigenspace has eigenvalue 4 and orthogonal axes $e_1-e_3,e_2-e_4$. Their respective marked fibre spans have dimensions 2 and 2 because $\det[u_2,u_4]=ab(z-1)\ne0$. The three spectral projections are polynomials in $B$ and their ranges are mutually orthogonal. The hull therefore has dimension $2+4+2=8$.

For $z=1$ the middle rank falls to 3. The first leakage has rank 2, yet the memory is $7-4=3$. This control separates immediate leakage from complete memory.

## 3. Recognition completion and minimum memory

**Fixed-observer theorem.** Let $V_r=\sum_{j=0}^r B^j\operatorname{ran}T$, with projection $P_r$. Put $V=\bigcup_r V_r$, $d=\dim V$. The minimum all-future record has dimension $d$ per independent initial field. The exact extra cost is $m=d-n$.

**Proof.** The least extension containing $V_r$ and $BV_r$ adds precisely $\operatorname{ran}((I-P_r)B^{r+1}T)$. Subtracting the old projection forces every one of these directions, and adding them suffices. A zero increment implies invariance and hence termination. The stable space reduces $B$ by self-adjointness. For arbitrary $q_0,p_0$, the output derivatives of orders $2j,2j+1$ are $(-1)^j T^*B^j$ applied to $q_0,p_0$, respectively. The invisible kernel is $V^\perp\oplus V^\perp$ by analyticity. Every sufficient linear record must have kernel inside it. Projection onto $V$ attains equality for each field.

**A second lower bound using only marked preparations.** For $q_0=Tx,p_0=0$ the signed even derivatives determine $M_j=T^*B^jT$. The block matrix $(M_{i+j})_{0\le i,j\le r}$ is the Gram of $[T,BT,\ldots,B^rT]$. It has eventual rank $d$. Any alternative constant second-order model with moments $U_0 A_0^j T_0$ factors that matrix through its configuration space, forcing at least $d$ coordinates. Restricting $B$ to $V$ attains the minimum. This concerns a dynamical realization, since storing the input $x$ alone and consulting a precomputed response table is a different task.

### The exact memory equation

Take any orthonormal complement $D$ to $T$. Put $A=T^*BT$, $F=D^*BT$, $C=D^*BD$. The coordinates $q=Tx+Dh$ obey

$$
x''=-Ax-F^*h,\qquad h''=-Fx-Ch.
$$

Let $Z=\sum_{j\ge0}\operatorname{ran}C^jF$. The space $\operatorname{ran}T\oplus DZ$ is invariant by the two block equations. Conversely $DF=BT-TA$ lies in $V$, and $DCh=BDh-TF^*h$ propagates membership. Hence $\dim Z=m$. On $Z$ let $S_C(s)$ solve $S_C''=-CS_C$, with initial data $(0,I)$, and set $R_C=S_C'$. For projected hidden initial data $h_0,h_1$, substitution gives

$$
x''=-Ax-F^*(R_C(s)h_0+S_C(s)h_1)
+\int_0^s F^*S_C(s-t)F x(t)\,dt .
$$

Differentiating the convolution twice verifies the equation and both initial values, including zero modes. The kernel determines $N_j=F^*C^jF$ by its signed odd derivatives. The block matrix $(N_{i+j})_{i,j=0}^r$ is the Gram of $[F,CF,\ldots,C^rF]$ and has eventual rank $m$. Any representation $N_j=U H^j V_0$ factors this matrix through the state of $H$, so even a non-Hermitian representation of these moments needs dimension at least $m$. Restriction to $Z$ attains it. This counts second-order memory coordinates. An independently initialized position and velocity require two records.

## 4. Arbitrary weighted graphs and local completion

For distinct eigenvalues let $E_\lambda$ be the graph spectral projections, $G_{ij}=u_i^*u_j$ and $W_\lambda=E_\lambda\circ G$, with entrywise product. Then

$$
d=\sum_\lambda\operatorname{rank}W_\lambda,\qquad
m=\sum_\lambda\operatorname{rank}W_\lambda-n.
$$

**Proof.** The projected seed $Y_\lambda=(E_\lambda\otimes I)T$ has Gram $W_\lambda$ by nodewise multiplication. Interpolating the indicator of each distinct eigenvalue gives a polynomial in $B$ with that spectral projection. Thus every projected seed lies in the hull, while every power of $B$ on the seed lies in their orthogonal sum. This proves the formula with multiplicities handled inside each projection.

### Sharp bounds with an exact nodewise cost

For each component $c$ put $n_c=|c|$ and $r_c=\dim\operatorname{span}\{u_i:i\in c\}$. The unrestricted memory and the minimum if completion must be a direct sum of node subspaces obey

$$
\sum_{c:\,r_c>1}r_c\ \le\ m\ \le\ m_{\mathrm{local}}
=\sum_c n_c(r_c-1).
$$

**Lower bound.** Work on one connected component. Its unit null vector $w$ is proportional to $(\sqrt{m_i})_i$, as follows from the weighted edge energy. Let $\Pi=ww^*\otimes I$. Then $H=T^*\Pi T$ has rank $r_c$ because every entry of $w$ is positive. If $r_c>1$, no nonzero $w\otimes v$ can lie in $\operatorname{ran}T$, as that would make all lines coincide. Hence $H$ has no eigenvalue 1 by equality in orthogonal projection. The Gram of $(I-P)\Pi T$ is $H-H^2$ of rank $r_c$. These directions belong to $V\ominus\operatorname{ran}T$. Components add independently. The bound is sharp for $L=\alpha(I-ww^*)$, $\alpha>0$, realized by $\kappa_{ij}=\alpha m_i m_j/(2\sum_k m_k)$. Only $T$ and $\Pi T$ are needed there.

**Local bound.** For a retained product $\bigoplus_i S_i$, apply $B$ to a vector supported at node $j$. Every positive edge $ij$ forces $S_j\subseteq S_i$, and conversely. The least choice is the common span on each component. It is invariant, proving the formula. The two cycle families attain the upper bound. Isolates cost zero. Zero memory is equivalent to coincident lines on each component. Indeed, the lower bound excludes every component with $r_c>1$, and the local construction closes each remaining component.

For example, take masses $(1,4,9,16)$ and lines $(e_1,e_1,e_2,e_2)$ in the complete graph construction with $\alpha=1$. The two projected ranks are 2 and 4. Six shared coordinates therefore suffice, while a nodewise invariant completion requires eight.

## 5. What a moving observer must retain

Fix a known $C^2$ isometry $T(s):\mathbb C^n\to\mathcal H$ on $[0,\tau]$, $\tau>0$, independently of the state being measured. Write $U=T^*$, $y=Uq$. Define $R_B,S_B$ as in §3 and

$$
O(s)=U(s)[R_B(s),S_B(s)],\qquad
\mathcal G=\int_0^\tau O(s)^*O(s)\,ds,\qquad \rho=\operatorname{rank}\mathcal G .
$$

**Moving recognition theorem.** The least complex linear initial record for the entire output is $\rho$. Beyond $(y(0),y'(0))$ the exact cost is $\rho-2n$.

**Proof.** For $z=(q_0,p_0)$ the output is $O(s)z$. Continuity and the integral of its squared norm give $\ker\mathcal G=\bigcap_s\ker O(s)$. A sufficient record must annihilate only invisible states. A basis of the joint row span attains the bound and decodes by row expansion at any $s$. The first two row blocks $[U,0]$ and $[U',U]$ at zero belong to this span by differentiation in finite dimension and have joint rank $2n$. Extend their rows to a basis. An invertible known remix of the readings preserves the joint kernel and, when differentiable, the initial pair rank. For constant $U$, §3 gives $\rho=2d$. On an unbounded interval the same row-span proof applies, with a finite set of times spanning the whole space.

### When do the readings alone close?

For all initial states, a local second-order law for $y$ from $(s,y,y')$ exists exactly when $\operatorname{ran}T(s)$ is a **fixed reducing subspace** of $B$. Indeed,

$$
y''=(U''-UB)q+2U'q'.
$$

At any seam point the initial-state flow is invertible. Holding $q=0$ and varying $q'$ in $\ker U$ forces $U'(I-P)=0$ with $P=U^*U$. Hence $U'=HU$ for $H=U'U^*$, skew-Hermitian by differentiating $UU^*=I$. Thus $P'=0$. Now $U''=(H'+H^2)U$. Varying $q$ in $\ker U$ with $q'=0$ forces $UB(I-P)=0$, the reducing condition. Conversely these identities give

$$
y''=2Hy'+(H'-H^2-UBU^*)y .
$$

If $\rho=2n$, each instantaneous pair spans the complete row space by the same rank argument, so such a law follows. Conversely the displayed linear law determines the output from that pair. A rotating basis within a fixed closed subspace costs zero. Genuine subspace motion requires a complementary record.

## 6. An exact moving control on both P2 families

Use the same $T,D,B$ as in §2. Prescribe the reference $h=D\mathbf 1$, $c(s)=R_B(s)h$. Each block $c_i(0)=v_i$ is unit, so all blocks remain nonzero on some common interval about zero. Take the observer row on node $i$ to be

$$
\frac{1}{\|c_i(s)\|}\big(c_{i2}(s),-c_{i1}(s)\big).
$$

The row multiplies a complex column directly. It starts at $u_i^*$ with zero derivative. It annihilates $c_i(s)$ identically, so the nonzero state $(h,0)$ is invisible and $\rho\le15$. This precomputed observer is the same for every tested initial state in a given family.

**Matching lower bound.** Drop the positive row normalization, an invertible remix. For a block vector $g$, let $D_0(g)$ consist of the four disjoint rows $(g_{i2},-g_{i1})$. Put $U=T^*$ and $V=D_0(-Bh)$. By differentiating the unnormalized output through order three its stacked matrix is

$$
Y=\begin{pmatrix}
U&0\\
0&U\\
V-UB&0\\
0&3V-UB
\end{pmatrix}.
$$

In node-major order, both coordinates of each node adjacent, displacement before velocity, delete row 12 and column 8 (one-based). The resulting determinants are

$$
\Delta_A=\frac{169869312}{390625},\qquad
\Delta_B=\frac{-180486144-270729216i}{390625}.
$$

These rational identities follow by substitution in $Y$ and exact determinant expansion. The verifier constructs the derivatives by the product rule, independently of the block display. Every derivative row is in the full observation span. The nonzero minors force $\rho\ge15$. The prefix ranks are $4,8,11,15$ for both sources. Thus seven extra complex state entries suffice beyond the eight initial readings and rates. Explicitly retain all second derivatives except the fourth node's, and all four third derivatives. The corresponding 15 rows reconstruct a representative by setting initial coordinate 8 to zero and solving the minor system. Every representative gives the same future output.

For the fixed observer the corresponding ranks are $4,8,12,16$ by invertibility of $F$. The moving example hides one displacement direction, leaving every velocity direction visible. Its odd total rank rules out splitting the minimum into two equal independent configuration and velocity counts.

## 7. Exact replay and limits

### A stopping rule that fails under motion

For an analytic schedule the span of all derivative rows at zero equals the complete row span by analytic continuation. For the derivative matrices $Q_j$ of $[R_B,S_B]$ use $Q_0=[I,0]$, $Q_1=[0,I]$, $Q_{j+2}=-BQ_j$. The $k$th observed derivative is

$$
\sum_{j=0}^k {k\choose j}U^{(j)}(0)Q_{k-j}.
$$

One plateau in these ranks cannot certify closure under motion. At a single isolated node with $B=0$, use the row $(1,s^k)/\sqrt{1+s^{2k}}$, $k>2$. After removing the common normalization the four independent functions are $1,s,s^k,s^{k+1}$. Rank 2 persists through order $k-1$ before rising to 4. For smooth nonanalytic schedules even all zero-point jets may miss later motion, as seen by replacing $s^k$ by $\exp(-1/s^2)$ extended by zero. The integral criterion remains valid.

### Certificate ledger

| Fixed control | Hull dimensions | Extra | Nodewise extra |
|:---|:---|---:|---:|
| P2 A or B | 4, 8 | 4 | 4 |
| Coincident lines | 4 | 0 | 0 |
| Orthogonal edge | 4, 8 | 4 | 4 |
| Equal lines at 2 and 4 | 4, 6, 7 | 3 | 4 |
| Mixed or unequal-mass path | 3, 5, 6 | 3 | 3 |
| Weighted complete graph | 4, 6 | 2 | 4 |
| Two edges and isolate | 5, 7 | 2 | 2 |

The companion verifier runs 258 checks using Python 3.12 and SymPy 1.14.0. It recomputes the Schur reduction, Gram ranks, leakage, spectral and moving minors using exact arithmetic. It imports neither earlier verifier. The separate source check compares six frozen Git blobs. See the [verifier](../04-operator-evolution/gpic-p3-observers/verify.py), [exact certificate](../04-operator-evolution/gpic-p3-observers/CERTIFICATE.json) and [scoped CI](../.github/workflows/gpic-p3-observers.yml).

These are finite consistency tests. The proofs apply to the stated linear response class. Unobserved physical preparations, moving schedules chosen from an unknown measured state, finite-noise rank decisions and dynamic hidden stiffness outside RCD-T4 require further input. No measurement or empirical selection of a force enters the calculation.

### Repository replay

From the repository root in a Python 3.12 environment, run

```sh
python3.12 -m pip install sympy==1.14.0 mpmath==1.3.0
python3.12 -IB 04-operator-evolution/gpic-p3-observers/verify.py --check-pins
python3.12 -OIB 04-operator-evolution/gpic-p3-observers/verify.py --check-pins
```

Both modes compare the recomputed JSON with the stored certificate byte for byte. The fixed-observer results remain in [GPIC-P3](NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md) with the original [GPIC-P2 source](NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md).
