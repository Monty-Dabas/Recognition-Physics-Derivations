#!/usr/bin/env python3
"""GPIC-P9 exact source, return algebra and mismatch controls."""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
P8PATH = "04-operator-evolution/gpic-causal-geometry/verify.py"
LOCAL = {
    "02-relational-response/NATIVE_OPERATIONAL_CAUSAL_GEOMETRY.md": "9b1844047a12dbfc998c4dcf59a91ff21edd14ef",
    "02-relational-response/NATIVE_COMPLEMENTARY_RESPONSE_SELECTION.md": "b69c700b7f8b6226470f0dc3e562d19f95c4203b",
    P8PATH: "0a8707b0888cd2acde073026c4adda8d3d1b9b24",
    "04-operator-evolution/gpic-causal-geometry/CERTIFICATE.json": "5109af78829d4ee1d4f347905fab7a633ace25a4",
}
UPSTREAM = {
    "Publications/papers/layered-shunya/prime-gamma-flux/SHUNYA_SCALE_CORRELATION.md": "ebd1064125105fbefae52b615a9372892c35c478",
    "Publications/papers/layered-shunya/prime-gamma-flux/SHUNYA_SOURCE_FAITHFULNESS.md": "3070bc546afe25514e9a1c7c63ce17bf00c3ae05",
    "Publications/papers/cut-recognition-generated-change/THEOREM.md": "81c0568a6662c13cd957f0ccd3255ab525c93c0d",
    "Recognition-Kernel-Framework/calculus/04-emk-connection/ADAPTIVE_EMK_GEOMETRY.md": "ff32b4ed52bf9b29ab86c19ff091b7d08b285902",
}
counts = {}
def chk(name, value):
    if not value:
        raise RuntimeError("failed: " + name)
    counts[name] = counts.get(name, 0) + 1

def blob(path):
    b = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(b)).encode() + b"\0" + b).hexdigest()

# Pin the helper before executing it, then pin the P8 inputs before
# reconstructing the entire actual Laurent source.
chk("P8 helper blob", blob(REPO / P8PATH) == LOCAL[P8PATH])
chk("P8 imported complex helper blob", blob(REPO / "04-operator-evolution/gpic-phase/verify.py") == "589d2391112d3bf4b26548f77f70a32d8ee43ff2")
spec = importlib.util.spec_from_file_location("p9_p8_helper", REPO / P8PATH)
p8 = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = p8
spec.loader.exec_module(p8)
C, I = p8.C, p8.I
ma, ms, mn, mm, md, eye, tr = p8.ma, p8.ms, p8.mn, p8.mm, p8.md, p8.eye, p8.tr
pa, ps, pn, pm, pd, unit, ev = p8.pa, p8.ps, p8.pn, p8.pm, p8.pd, p8.unit, p8.ev
X = {(0,1): C(1), (1,0): C(1)}
Y = {(0,1): -I, (1,0): I}
Z0 = {(0,0): C(1), (1,1): C(-1)}
J = eye(2)

def add_all(matrices):
    out = {}
    for a in matrices:
        out = ma(out, a)
    return out

def embed(a, row, col):
    return {(i+row,j+col): v for (i,j),v in a.items()}

def block(a, n, i, j):
    return {(r-i*n,s-j*n): v for (r,s),v in a.items()
            if i*n <= r < (i+1)*n and j*n <= s < (j+1)*n}

def diag(mats, n):
    return add_all(embed(m, j*n, j*n) for j,m in enumerate(mats))

def pdiag(a, b, n):
    return {k: diag([a.get(k,{}), b.get(k,{})],n) for k in sorted(a.keys()|b.keys())}

def linear(As, k):
    return add_all(ms(t,a) for a,t in zip(As,k))

def gram(As, n):
    rows = []
    for a in As:
        row = []
        for b in As:
            t = tr(mm(a,b),n)/n
            chk("real ordered trace form", t.i == 0)
            row.append(t.r)
        rows.append(tuple(row))
    return tuple(rows)

def qform(G,k):
    return sum(G[i][j]*k[i]*k[j] for i,j in product(range(len(G)),repeat=2))

def hs2(a):
    return sum((v.norm() for v in a.values()), F(0))

def check_cliff(As, n):
    G = gram(As,n)
    for i,j in product(range(len(As)),repeat=2):
        chk("Hermitian principal jets", md(As[i]) == As[i])
        chk("scalar-square polarized return",
            ma(mm(As[i],As[j]),mm(As[j],As[i])) == ms(2*G[i][j],eye(n)))
    return G

def polynomial_projectors(B, values, n):
    res = []
    for i,b in enumerate(values):
        e = eye(n)
        for j,a in enumerate(values):
            if j != i:
                e = ms(1/(b-a),mm(e,mn(B,ms(a,eye(n)))))
        res.append(e)
    return res

def source_cases():
    # P8's independent comparison to the archived native matrices occurs
    # inside build_source; include its counted exact identities explicitly.
    p8.counts.clear()
    Z, Ax, Ay = p8.build_source()
    inputs = dict(p8.counts)
    As = [Ax,Ay]
    Z2 = pm(Z,Z)
    dil = {(2*x,2*y): a for (x,y),a in Z.items()}
    results = []
    for name,src in [("source",Z),("power",Z2),("dilation",dil)]:
        m = 1 if name == "source" else 2
        chk(name+" full Laurent unitarity",pm(pd(src),src)==unit(eye(16)))
        chk(name+" center identity",ev(src)==eye(16))
        Bs = [ev(src,axis=j) for j in range(2)]
        chk(name+" derivative product or dilation",Bs==[ms(m,a) for a in As])
        G = check_cliff(Bs,16)
        chk(name+" derived count form",G==((F(m*m,2),F(0)),(F(0),F(m*m,2))))
        results.append({"source":name,"Laurent_shifts":len(src),"squared_radius":str(G[0][0])})
    # Joint ordered returns and their polynomial projectors on the actual
    # doubled native source. Rational pointwise change of marked frame.
    S = add_all([embed(ms(F(3,5),eye(16)),0,0),
                 embed(ms(F(-4,5),eye(16)),0,16),
                 embed(ms(F(4,5),eye(16)),16,0),
                 embed(ms(F(3,5),eye(16)),16,16)])
    chk("rational native source mixer orthogonal", mm(md(S),S)==eye(32))
    U = pdiag(Z,Z2,16)
    V = {k:mm(mm(S,a),md(S)) for k,a in U.items()}
    chk("actual direct-sum Laurent inverse",pd(U)==pdiag(pd(Z),pd(Z2),16))
    for k in V:
        chk("full source mixer coefficient inverse",mm(mm(md(S),V[k]),S)==U[k])
        chk("mixed off-diagonal Laurent coefficient",
            block(V[k],16,0,1)==ms(F(12,25),mn(Z.get(k,{}),Z2.get(k,{}))))
    chk("actual mixed center identity",ev(V)==eye(32))
    for i in range(2):
        Ai=ev(V,axis=i)
        chk("native mixing really off diagonal",block(Ai,16,0,1)==ms(F(-12,25),As[i]) and bool(As[i]))
        chk("mixed jet full conjugacy",Ai==mm(mm(S,diag([As[i],ms(2,As[i])],16)),md(S)))
    # Polynomial projectors under many exact common directional probes.
    for k in [(F(a,3),F(b,5)) for a,b in product(range(-3,4),repeat=2) if a or b]:
        ak=linear([ev(V,axis=0),ev(V,axis=1)],k)
        Q=mm(ak,ak)
        q=(k[0]**2+k[1]**2)/2
        es=polynomial_projectors(Q,[q,4*q],32)
        for j,e in enumerate(es):
            target=mm(mm(S,embed(eye(16),16*j,16*j)),md(S))
            chk("actual intrinsic mixed causal projector",e==target)
            chk("actual projector positive orthogonal",mm(e,e)==md(e)==e)
        chk("actual projectors resolve full source",ma(*es)==eye(32) and mm(*es)=={})
    # Localized source preparation at the origin: every address coefficient
    # evolves by the same pointwise isometry. Check actual detector fractions,
    # not a phase-grid inference about the all-scale cone.
    detector_cases=0
    for j in [0,5,15,16,23,31]:
        v={(j,0):C(1)}
        w=mm(S,v)
        a={k:mm(m,v) for k,m in U.items()}
        b={k:mm(m,w) for k,m in V.items()}
        chk("actual localized total norm",sum(hs2(x) for x in a.values())==sum(hs2(x) for x in b.values())==1)
        for k in a:
            chk("pointwise full Laurent transfer",b[k]==mm(S,a[k]))
        for r in [0,1,2]:
            for sign in [-1,1]:
                region=[k for k in a if abs(k[0])<=r and sign*k[1]>=0]
                chk("exact actual detector fraction transfer",sum(hs2(a[k]) for k in region)==sum(hs2(b[k]) for k in region))
                detector_cases+=1
    # Distinct real native phase gradients: power/dilation after carrier
    # re-centering multiply the branch jets, even though the norm is retained.
    carrier_cases=0
    for t,u in [(F(2,55),F(2,71)),(F(20,73),F(1,22)),(F(10,37),F(10,37))]:
        for sx,sy in product([-1,1],repeat=2):
            z,w,ze,v,ell=p8.carrier(sx*t,sy*u)
            chk("regular actual carriers",0<ell<3 and all(v))
            W={(x,y):ms(p8.cp(z,x)*p8.cp(w,y)/ze,a) for (x,y),a in Z.items()}
            P=ms(C(1)/(ze-ze.conj()),mn(ev(Z,z,w),ms(ze.conj(),eye(16))))
            chk("native regular carrier projector",mm(P,P)==md(P)==P and tr(P,16)==C(8))
            W0=ev(W)
            chk("native normalized branch",mm(P,W0)==mm(W0,P)==P)
            for i in range(2):
                Wi=ev(W,axis=i)
                powerjet=ma(mm(W0,Wi),mm(Wi,W0))
                dilationjet=ev({(2*x,2*y):a for (x,y),a in W.items()},axis=i)
                chk("actual carrier power doubled directional jet",mm(mm(P,powerjet),P)==ms(2*v[i],P))
                chk("actual carrier dilation doubled directional jet",mm(mm(P,dilationjet),P)==ms(2*v[i],P))
            carrier_cases+=1
    return inputs,results,detector_cases,carrier_cases

def return_cases():
    # Several forms, shared forms, arbitrary positive rotations of the
    # marked directions (not reinterpretation of sector-dependent clocks).
    examples=[
        ((1,0),(0,1)),
        ((2,0),(0,2)),
        ((1,1),(0,1)),
        ((1,0),(1,1)),
        ((F(3,5),F(4,5)),(F(-4,5),F(3,5))),
        ((2,0),(1,1)),
        ((1,1),(0,1)),
    ]
    As=[[linear([X,Z0],row) for row in E] for E in examples]
    G=[check_cliff(a,2) for a in As]
    classes=list(dict.fromkeys(G))
    n=2*len(As)
    full=[diag([a[i] for a in As],2) for i in range(2)]
    R=[ms(F(1,2),ma(mm(full[i],full[j]),mm(full[j],full[i]))) for i,j in [(0,0),(0,1),(1,1)]]
    for a,b in combinations(R,2):
        chk("all ordered returns commute",mm(a,b)==mm(b,a))
    for r,A in product(R,full):
        chk("label-free return centrality gate",mm(r,A)==mm(A,r))
    selected=None
    for k in [(F(1),F(t)) for t in range(-40,41)]:
        if len({qform(C0,k) for C0 in classes})==len(classes):
            selected=k
            break
    chk("rational separating probe found",selected is not None)
    values=[qform(C0,selected) for C0 in classes]
    B=mm(linear(full,selected),linear(full,selected))
    es=polynomial_projectors(B,values,n)
    for a,e in enumerate(es):
        target=diag([J if g==classes[a] else {} for g in G],2)
        chk("interpolation returns actual causal class",e==target)
        chk("primitive class projection",mm(e,e)==md(e)==e and bool(e))
        for A in full:
            chk("intrinsic projector reduces signed pencil",mm(e,A)==mm(A,e))
        for b,f in enumerate(es):
            chk("orthogonality of independent classes",mm(e,f)==(e if a==b else {}))
    chk("return projectors resolve identity",add_all(es)==eye(n))
    for pos,r in enumerate(R):
        i,j=[(0,0),(0,1),(1,1)][pos]
        chk("recover original return operator from classes",add_all(ms(g[i][j],e) for g,e in zip(classes,es))==r)
    # Every ordered pair, including matching nonidentical pencils and
    # mismatching C, checked with nonunitary rectangular-style map.
    L={(0,0):C(2), (0,1):C(F(1,3),F(1,7)), (1,1):C(-1)}
    probes=[(1,0),(0,1),(1,1)]
    cases=0
    for a,b in product(range(len(As)),repeat=2):
        preserved=[]
        for k in probes+[(F(2,3),F(-4,5)),(F(-3,4),F(5,7))]:
            A,B=linear(As[a],k),linear(As[b],k)
            D=mn(mm(B,L),mm(L,A))
            D2=mn(mm(mm(B,B),L),mm(L,mm(A,A)))
            diff=qform(G[b],k)-qform(G[a],k)
            chk("general signed defect factorization",D2==ma(mm(B,D),mm(D,A)))
            chk("directional scalar mismatch",D2==ms(diff,L))
            chk("exact HS squared even defect",hs2(D2)==diff**2*hs2(L))
            preserved.append(not D2)
            # Algebraic (squared) form of the root-bound with no numerical
            # square-root approximation: (sqrt(p)-sqrt(q))^2 <= r iff
            # p+q-r <= 0 or (p+q-r)^2 <= 4*p*q.
            p,q=qform(G[a],k),qform(G[b],k)
            r=hs2(D)/hs2(L)
            chk("HS directional root defect bound",p+q-r<=0 or (p+q-r)**2<=4*p*q)
            cases+=1
        chk("finite probe gate equivalent to form equality",all(preserved[:3])==(G[a]==G[b]))
        port=embed(L,2*b,2*a)
        commutes=all(mm(port,r)==mm(r,port) for r in R)
        chk("return commutant partitions nonzero port",commutes==(G[a]==G[b]))
    # Coordinate congruence from arbitrary rational B, not a fit.
    for a in As:
        g=gram(a,2)
        for B in [((1,2),(0,1)),((0,1),(-1,0)),((F(1,2),0),(1,3))]:
            bs=[linear(a,[B[i][j] for i in range(2)]) for j in range(2)]
            h=gram(bs,2)
            expected=tuple(tuple(sum(B[r][i]*g[r][s]*B[s][j] for r,s in product(range(2),repeat=2)) for j in range(2)) for i in range(2))
            chk("exact address congruence",h==expected)
            for k in probes:
                b_k=tuple(sum(B[i][j]*k[j] for j in range(2)) for i in range(2))
                chk("marked coordinate return consistency",linear(bs,k)==linear(a,b_k))
    sharp=0
    for a,b in product([F(0),F(1,3),F(1),F(5,2)],repeat=2):
        for k in [(3,4),(5,-12),(0,1),(1,0),(0,0)]:
            A=ms(a,linear([X,Z0],k))
            B=ms(b,linear([X,Z0],k))
            D=mn(B,A)
            root=p8.exact_root(F(k[0]**2+k[1]**2))
            chk("sharp scaled pencil HS speed bound",hs2(D)==2*((a-b)*root)**2)
            chk("sharp scaled pencil operator norm square",mm(D,D)==ms(((a-b)*root)**2,J))
            sharp+=1
    # Graph components are determined by actually admitted ports; identical
    # forms can remain in disconnected vertices.
    edges=[(a,b) for a,b in combinations(range(len(G)),2) if G[a]==G[b]]
    covered=set()
    components=[]
    for j in range(len(G)):
        if j in covered: continue
        seen={j}
        while True:
            new=seen|{b for a,b in edges if a in seen}|{a for a,b in edges if b in seen}
            if new==seen:break
            seen=new
        covered|=seen
        components.append(sorted(seen))
        chk("maximal possible return graph component",seen=={k for k,g in enumerate(G) if g==G[j]})
    return {"sector_count":len(As),"return_class_count":len(classes),
            "class_components":components,"separating_probe":[str(x) for x in selected],
            "separating_values":[str(x) for x in values],"port_direction_cases":cases,
            "sharp_scaled_cases":sharp}

def controls():
    a=[X,Y,Z0]
    b=[X,Y,ms(-1,Z0)]
    g,h=check_cliff(a,2),check_cliff(b,2)
    chk("opposite-phase pencils same even return",g==h)
    p=mm(mm(*a[:2]),a[2])
    q=mm(mm(*b[:2]),b[2])
    chk("opposite signed pseudoscalars",p==ms(I,J) and q==ms(-I,J))
    # Each matrix unit independently has nonzero product obstruction.
    for i,j in product(range(2),repeat=2):
        l={(i,j):C(1)}
        chk("signed orientation cannot intertwine nonzero port",mn(mm(q,l),mm(l,p))==ms(-2*I,l))
    # Failure of centrality rules out every reducing scalar-square
    # sector decomposition on this otherwise positive Hermitian pencil.
    noncentral={(0,0):C(1),(1,1):C(2)}
    bad=mm(noncentral,noncentral)
    chk("noncentral source negative gate",bool(mn(mm(bad,X),mm(X,bad))))
    # Non-Clifford receiver shares a subrepresentation but has a wider cone.
    Bs=[diag([s,ms(2,s)],2) for s in [X,Z0]]
    l=embed(J,0,0)
    for i,A in enumerate([X,Z0]):
        chk("proper signed embedding",mm(Bs[i],l)==mm(l,A))
    chk("unequal branch square in non-Clifford target",mm(Bs[0],Bs[0])==diag([J,ms(4,J)],2))
    # Coupled local first-order model with conserved total density, two
    # characteristic bands, and nonzero Hermitian zero-order exchange.
    V=ma(embed(J,0,2),embed(J,2,0))
    chk("genuine local mixer Hermitian",md(V)==V)
    R=mm(Bs[0],Bs[0])
    chk("genuine local mixer fails even preservation",mn(mm(R,V),mm(V,R))==ma(embed(ms(-3,J),0,2),embed(ms(3,J),2,0)))
    for a,b in product(range(-3,4),repeat=2):
        k=(F(a,3),F(b,5))
        A=linear(Bs,k)
        r=k[0]**2+k[1]**2
        chk("two characteristic quadratic factors",mm(mn(mm(A,A),ms(r,eye(4))),mn(mm(A,A),ms(4*r,eye(4))))=={})
        K=ma(A,V)
        chk("local total generator exact skew under i",md(ms(-I,K))==ms(I,K))
        # Exact opposite branch density derivative for local V action.
        v={(0,0):C(1), (1,0):C(k[0]), (2,0):C(k[1],1), (3,0):C(0,k[0])}
        dv=ms(-I,mm(V,v))
        flux=[]
        for ix in [0,1]:
            f=2*sum((v.get((j,0),C()).conj()*dv.get((j,0),C()) for j in range(2*ix,2*ix+2)),C()).r
            flux.append(f)
        chk("actual nonzero reciprocal sector density exchange",flux[0]==2*(1+k[0]**2) and flux[1]==-flux[0])
    # Rank-one probe shortage positive form: axes alone miss cross term.
    G=((F(1),F(0)),(F(0),F(1)))
    H=((F(1),F(1,3)),(F(1,3),F(1)))
    chk("missing mixed probe nonunique positive form",qform(G,(1,0))==qform(H,(1,0)) and qform(G,(0,1))==qform(H,(0,1)) and qform(G,(1,1))!=qform(H,(1,1)) and H[0][0]*H[1][1]-H[0][1]**2>0)

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument("--upstream-root",type=Path,default=REPO/".p9-sources")
    arg.add_argument("--check",action="store_true")
    args=arg.parse_args()
    pins={**p8.PINS,**LOCAL}
    for p,h in pins.items():
        chk("pinned local blob "+p,blob(REPO/p)==h)
    for p,h in UPSTREAM.items():
        chk("pinned upstream blob "+p,blob(args.upstream_root/p)==h)
    native,sources,detectors,carriers=source_cases()
    result=return_cases()
    controls()
    allchecks=sum(counts.values())+sum(native.values())
    record={"theorem":"GPIC-P9","local_source_blobs":pins,"upstream_source_blobs":UPSTREAM,
            "exact_checks":allchecks,"checks":counts,"P8_native_reconstruction_checks":native,
            "native_source_comparisons":sources,"native_detector_cases":detectors,
            "native_carrier_cases":carriers,"return_algebra_cases":result,
            "scope":"finite exact algebra, actual archived Laurent source and synthetic controls; all-scale realization from written P8/P9 proofs, not physical calibration"}
    raw=(json.dumps(record,indent=2,sort_keys=True)+"\n").encode()
    dest=ROOT/"CERTIFICATE.json"
    if args.check:
        if dest.read_bytes()!=raw:raise RuntimeError("certificate mismatch")
    else:dest.write_bytes(raw)
    print(f"{allchecks} exact checks; certificate SHA256 {hashlib.sha256(raw).hexdigest()}")

if __name__=="__main__":
    main()
