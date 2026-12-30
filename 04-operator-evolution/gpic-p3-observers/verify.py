"""Independent GPIC-P3 supplement. Python 3.12, SymPy 1.14.0, exact arithmetic."""
import argparse
import hashlib
import json
from itertools import combinations
from math import comb
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
PINS = {
    "02-relational-response/NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md":
        "65a603c5de7cb6df4812c50c2d0e6098099dffee",
    "02-relational-response/NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md":
        "bf0a34320b3ba2f4a4616b49a6c8bda884149595",
    "04-operator-evolution/gpic-phase/verify.py": "589d2391112d3bf4b26548f77f70a32d8ee43ff2",
    "04-operator-evolution/gpic-phase/CERTIFICATE.json": "d286e1d2ef078558b3d8dcec4f2fd2399c938cf9",
    "04-operator-evolution/gpic-adaptive/verify.py": "6d8aef0599abd0ead9049bc8062e3aa4ffce0dfa",
    "04-operator-evolution/gpic-adaptive/CERTIFICATE.json": "8a2a8e80d5c859bd8f294d10e200a2469e5a8ff6",
}
I, R, mat, eye, zeros = sp.I, sp.Rational, sp.Matrix, sp.eye, sp.zeros
a, b = R(3, 5), R(4, 5)
e, f = mat([1, 0]), mat([0, 1])
J = mat([[0, -1], [1, 0]])
checks = 0


def eq(x, y, label):
    global checks
    if isinstance(x, sp.MatrixBase):
        same = (x - y).applyfunc(sp.expand).is_zero_matrix is True
    elif isinstance(x, sp.Expr):
        same = sp.expand(x - y) == 0
    else:
        same = x == y
    if not same:
        raise ValueError(f"{label}: {x} != {y}")
    checks += 1


def rank(x):
    # DomainMatrix avoids numerical thresholds, including for Gaussian rationals.
    if x.has(sp.Float):
        raise TypeError("inexact input")
    return x.to_DM().to_field().rank()


def graph(roots, edges):
    n = len(roots)
    K = zeros(n)
    for i, j, w in edges:
        v = eye(n)[:, i] - eye(n)[:, j]
        K += w * v * v.T
    S = sp.diag(*roots).inv()
    return 2 * S * K * S


def hull(A, X):
    cur = X
    profile = [rank(cur)]
    for _ in range(A.rows + 1):
        X = A * X
        nxt = cur.row_join(X)
        r = rank(nxt)
        if r == profile[-1]:
            return cur, profile
        profile.append(r)
        cur = nxt
    raise ValueError("no stabilization")


def study(L, us, components, predicted, eigs=None):
    n = L.rows
    B = sp.kronecker_product(L, eye(2))
    T = sp.diag(*us)
    D = sp.diag(*[J * u.conjugate() for u in us])
    U = T.row_join(D)
    eq(U.H * U, eye(2*n), "unitary split")
    A, F, C = T.H * B * T, D.H * B * T, D.H * B * D
    eq(B*T, T*A + D*F, "source split")
    eq(B*D, T*F.H + D*C, "complement split")
    eq(T.H*B**2*T - A**2, F.H*F, "fourth derivative defect")
    X, profile = hull(B, T)
    H, hidden = hull(C, F)
    d = profile[-1]
    eq(profile, predicted, "completion profile")
    eq(rank(X.H * X), d, "moment Gram")
    eq(rank(H.H * H), d-n, "hidden Hankel")
    eq(rank(X.row_join(D*H)), d, "memory in hull")
    eq(rank(T.row_join(D*H)), d, "attainment")
    eq(hidden, [x-n for x in profile[1:]] or [0], "all layers")
    floor = local = 0
    for comp in components:
        r = rank(mat.hstack(*(us[j] for j in comp)))
        floor += r if r > 1 else 0
        local += (r-1)*len(comp)
    eq(floor <= d-n <= local, True, "component bounds")
    out = dict(profile=profile, hidden_profile=hidden, memory=d-n,
               sharp_lower=floor, node_local=local)
    if eigs is not None:
        ranks, Es = [], []
        G = mat.hstack(*us)
        for lam in eigs:
            E = eye(n)
            for mu in eigs:
                if lam != mu:
                    E = E * (L-mu*eye(n)) / (lam-mu)
            eq(E, E.H, "self adjoint")
            eq(E*E, E, "idempotent")
            eq(L*E, lam*E, "eigenprojection")
            Y = sp.kronecker_product(E, eye(2))*T
            W = E.multiply_elementwise(G.H*G)
            eq(Y.H*Y, W, "marked Gram")
            eq(rank(Y), rank(W), "rank identity")
            Es.append(E)
            ranks.append(rank(W))
        eq(sum(Es, zeros(n)), eye(n), "resolution of identity")
        eq(sum(ranks), d, "spectral count")
        out["spectral_ranks"] = ranks
        out["eigenvalues"] = list(map(str, eigs))
    return out, B, T, D, F


def jet_stack(B, derivatives):
    """Rows for derivatives of U(s) q(s), U a prescribed readout matrix."""
    m = B.rows
    Q = [eye(m).row_join(zeros(m)), zeros(m).row_join(eye(m))]
    rows = []
    profile = []
    for k, U in enumerate(derivatives):
        if k >= 2:
            Q.append(-B * Q[k-2])
        rows.append(sum((comb(k, j)*derivatives[j]*Q[k-j]
                         for j in range(k+1)), zeros(U.rows, 2*m)))
        profile.append(rank(mat.vstack(*rows)))
    return mat.vstack(*rows), profile


def moving(B, T, D, z):
    base = T.H
    zero = zeros(4, 8)
    _, fixed = jet_stack(B, [base, zero, zero, zero])
    eq(fixed, [4, 8, 12, 16], "fixed all-state observation")
    # Prescribe a reference solution before seeing the state under observation.
    h = D * sp.ones(4, 1)
    def read(c):
        return sp.diag(*[mat([[c[i+1], -c[i]]]) for i in range(0, 8, 2)])
    eq(read(h), base, "same starting frame")
    U2 = read(-B*h)
    eq(rank(U2*D) > 0, True, "actual line movement")
    Y, p = jet_stack(B, [base, zero, U2, zero])
    eq(p, [4, 8, 11, 15], "tracking ranks")
    eq(Y*h.col_join(zeros(8, 1)), zeros(16, 1), "blind reference jets")
    # Delete one row and column in zero-based indexing.
    minor = sp.expand(Y.minor_submatrix(11, 7).det(method="domain-ge"))
    target = 169869312 if z == -1 else -180486144 - 270729216*I
    eq(minor, target / sp.Integer(390625), "rank-15 witness")
    # A gauge changes the reading by an invertible time-dependent diagonal.
    G = sp.diag(I, 2*I, -I, 3*I)
    gauge, gp = jet_stack(B, [G**k*base for k in range(4)])
    eq(gp, fixed, "gauge preserves jets")
    eq(rank(gauge), 16, "gauge complete")
    return dict(fixed=fixed, tracking=p, gauge=gp, extra_after_y_dy=p[-1]-8,
                minor_15=str(minor))


def trials():
    cycle = [(j, (j+1) % 4, 1) for j in range(4)]
    L = graph([1]*4, cycle)
    # Independent Schur reduction of four edges with two legs of stiffness 2.
    expanded = [(v, 4+k, 2) for k, (i, j, _) in enumerate(cycle) for v in (i, j)]
    K = graph([1]*8, expanded)/2
    eq(2*(K[:4, :4]-K[:4, 4:]*K[4:, 4:].inv()*K[4:, :4]), L, "RCD source")
    ans = {}
    all4 = [range(4)]
    for name, z in [("A", -1), ("B", I)]:
        us = [e, mat([a, b]), f, mat([a, b*z])]
        out, B, T, D, F = study(L, us, all4, [4, 8], [0, 4, 8])
        eq(out["spectral_ranks"], [2, 4, 2], "P2 cycle")
        loop = sp.prod((us[i].H*us[j])[0] for i, j, _ in cycle)
        eq(loop, z*R(144, 625), "loop")
        eq(F.T, -F, "skew leakage")
        det = sp.expand(F.det())
        eq(det, 16*a*a*b*b*(z-1)**2, "leak determinant")
        eq(rank(F), 4, "full leak")
        eq((F.H*F).det(), sp.expand(det*det.conjugate()), "squared determinant")
        eq(T.row_join(B*T).det(method="domain-ge"), det, "independent hull determinant")
        out.update(loop=str(loop), det_F=str(det), moving=moving(B, T, D, z))
        ans[name] = out
    for name, us, profile in [("coincident", [e]*4, [4]), ("orthogonal", [e,f,f,e], [4,8]),
                              ("parallel_opposites", [e, mat([a,b]), f, mat([a,b])], [4,6,7])]:
        ans[name] = study(L, us, all4, profile, [0,4,8])[0]
    for name, roots, u, spec in [("mixed", [1]*3, mat([a,I*b]), [0,2,6]),
                                  ("unequal_mass", [1,2,3], mat([a,b]), None)]:
        path = graph(roots, [(0,1,1),(1,2,1)])
        ans[name] = study(path, [e,u,f], [range(3)], [3,5,6], spec)[0]
    roots = [1,2,3,4]
    edges = [(i,j,R(roots[i]**2*roots[j]**2, 60)) for i,j in combinations(range(4),2)]
    complete = graph(roots, edges)
    eq(complete, eye(4)-mat(roots)*mat(roots).T/30, "two spectral levels")
    ans["sharp_weighted"] = study(complete, [e,e,f,f], all4, [4,6], [0,1])[0]
    split = graph([1]*5, [(0,1,R(3,2)), (2,3,R(3,2))])
    ans["disconnected"] = study(split, [e,f,e,e,f], [[0,1],[2,3],[4]], [5,7], [0,6])[0]
    _, p = jet_stack(zeros(2), [e.T] + [zeros(1,2)]*4 + [120*f.T, zeros(1,2)])
    eq(p, [1,2,2,2,2,3,4], "delayed recognition")
    ans["late_observer_jet_ranks"] = p
    return ans


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-pins", action="store_true", help="also check repository files")
    parser.add_argument("--emit", action="store_true", help="print computed JSON instead of comparing")
    args = parser.parse_args()
    if args.check_pins:
        for path, wanted in PINS.items():
            data = (HERE.parents[1] / path).read_bytes()
            blob = hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
            if blob != wanted:
                raise SystemExit("Source mismatch: " + path)
    cases = trials()
    doc = dict(schema="GPIC-P3-supplement-v1", expected_source_blobs=PINS,
               cases=cases, checks=checks, scope="Finite exact controls for written theorems")
    raw = (json.dumps(doc, indent=2, sort_keys=True) + "\n").encode()
    if args.emit:
        print(raw.decode(), end="")
    elif raw != (HERE / "CERTIFICATE.json").read_bytes():
        raise SystemExit("Certificate mismatch")
    else:
        print(f"PASS {checks} exact checks, pins checked={args.check_pins}, "
              f"SHA256 {hashlib.sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
