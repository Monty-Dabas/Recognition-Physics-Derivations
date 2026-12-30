#!/usr/bin/env python3
"""Finite rational controls for GPIC-P6; no physical source evaluation."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import argparse, hashlib, json

ROOT = Path(__file__).resolve().parent
PIN = {
    "layered": "867e12e86e18cd92800a814f9aa3d16e30cfe352",
    "sce": "a05e51787cbd7b13c12c9d826bb98e8fde40082a",
    "rcg": "81c0568a6662c13cd957f0ccd3255ab525c93c0d",
    "ssc": "ebd1064125105fbefae52b615a9372892c35c478",
    "ssft": "3070bc546afe25514e9a1c7c63ce17bf00c3ae05",
    "rcd": "031de9a841b90dd643bc93e3e60a2ae066ea8f9d",
}
LOCAL = "cdf3fb5ce1c91f1d70324950ba692d493c04e197"
counts = {}
def check(label, condition):
    if not condition:
        raise RuntimeError("failed: " + label)
    counts[label] = counts.get(label, 0) + 1
def blob(path):
    data = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
def mat(rows):
    return tuple(tuple(Q(x) for x in r) for r in rows)
def zero(n):
    return mat([[0]*n for _ in range(n)])
def eye(n):
    return mat([[i==j for j in range(n)] for i in range(n)])
def diag(v):
    return mat([[x if i==j else 0 for j in range(len(v))] for i,x in enumerate(v)])
def add(x,y):
    return tuple(tuple(a+b for a,b in zip(r,s)) for r,s in zip(x,y))
def scale(t,x):
    return tuple(tuple(t*a for a in r) for r in x)
def sub(x,y):
    return add(x,scale(-1,y))
def adj(x):
    return tuple(zip(*x))
def mul(x,y):
    return tuple(tuple(sum((a*b for a,b in zip(r,c)),Q(0)) for c in adj(y)) for r in x)
def power(x,n):
    out=eye(len(x))
    for _ in range(n):
        out=mul(out,x)
    return out
def tr(x):
    return sum((r[i] for i,r in enumerate(x)),Q(0))
def norm(x):
    return tr(mul(adj(x),x))
def inner(x,y):
    return tr(mul(adj(x),y))
def sum_mat(xs,n):
    out=zero(n)
    for x in xs:
        out=add(out,x)
    return out
def weighted(xs,ws):
    return sum_mat((scale(w,x) for x,w in zip(xs,ws)),len(xs[0]))
def mean(xs,ws):
    return scale(1/sum(ws,Q(0)),weighted(xs,ws))
def block_diag(x,y):
    n,m=len(x),len(y)
    return tuple(tuple(r)+tuple([Q(0)]*m) for r in x)+tuple(tuple([Q(0)]*n)+tuple(r) for r in y)
def anti(x,y):
    return add(mul(x,y),mul(y,x))
def inv(x):
    n=len(x)
    a=[list(r)+list(s) for r,s in zip(x,eye(n))]
    for j in range(n):
        k=next((k for k in range(j,n) if a[k][j]),None)
        if k is None:
            raise ValueError("singular")
        a[j],a[k]=a[k],a[j]
        v=a[j][j]
        a[j]=[z/v for z in a[j]]
        for k in range(n):
            if k!=j:
                v=a[k][j]
                a[k]=[z-v*u for z,u in zip(a[k],a[j])]
    return tuple(tuple(r[n:]) for r in a)
def cost2(x):
    # anisotropic, conjugation invariant quadratic (trace term separate)
    return norm(x)+Q(2,7)*tr(x)**2
def cost4(x):
    return tr(power(x,4))
def sum_cost(xs,ws,m,cost):
    return sum((w*cost(sub(x,m)) for x,w in zip(xs,ws)),Q(0))
def grad4(x):
    return scale(4,power(x,3))
def rotate(t):
    return mat([[(1-t*t)/(1+t*t),-2*t/(1+t*t)],[2*t/(1+t*t),(1-t*t)/(1+t*t)]])
R=mat([[0,-1],[1,0]])
Z=diag([1,-1])
I=eye(2)
def cayley(a,z):
    return mul(mul(add(eye(len(a)),a),inv(sub(eye(len(a)),a))),z)
def cayley_inv(k,z):
    w=mul(k,z)
    return mul(sub(w,eye(len(k))),inv(add(w,eye(len(k)))))
def cut_on_plane(t):
    return cayley(scale(t,R),Z)
def rank1(n,i):
    return diag([1 if k==i else -1 for k in range(n)])
def traceless(x):
    return sub(x,scale(tr(x)/len(x),eye(len(x))))

def controls():
    # Full weighted contrast projection, involution, exact odd first jet,
    # norm conservation and an anisotropic quadratic ledger.
    vals=[Q(-3,2),Q(-1,3),Q(0),Q(1,2),Q(2)]
    samples=[mat([[a,b],[b,c]]) for a,b,c in product(vals,repeat=3)]
    n=2
    cases=0
    for i,x in enumerate(samples):
        y=samples[(7*i+13)%len(samples)]
        z=samples[(11*i+29)%len(samples)]
        for ws in [(Q(1),Q(1),Q(1)),(Q(1),Q(4),Q(9)),(Q(2),Q(3),Q(5))]:
            xs=(x,y,z)
            b=mean(xs,ws)
            vs=tuple(sub(u,b) for u in xs)
            reflected=tuple(sub(scale(2,b),u) for u in xs)
            check("contrast mean",mean(reflected,ws)==b)
            check("contrast involution",tuple(sub(scale(2,b),u) for u in reflected)==xs)
            check("contrast sum",weighted(vs,ws)==zero(n))
            check("orthogonal Hilbert budget",
                  sum(w*norm(u) for u,w in zip(xs,ws))
                  ==sum(ws)*norm(b)+sum(w*norm(v) for v,w in zip(vs,ws)))
            h=samples[(3*i+5)%len(samples)]
            m=add(b,h)
            check("geometric quadratic ledger",
                  sum_cost(xs,ws,m,cost2)==sum_cost(xs,ws,b,cost2)+sum(ws)*cost2(h))
            check("quadratic response invariance",
                  sum_cost(xs,ws,m,cost2)==sum_cost(reflected,ws,m,cost2))
            check("even response reflection",
                  sum_cost(reflected,ws,m,cost4)==sum_cost(xs,ws,sub(b,h),cost4))
            check("zero scalar odd jet base",
                  sum_cost(xs,ws,b,cost4)==sum_cost(reflected,ws,b,cost4))
            def odd(t):
                m=add(b,scale(t,h))
                return sum_cost(xs,ws,m,cost4)-sum_cost(reflected,ws,m,cost4)
            # odd is degree <=3 so (8 D(1)-D(2))/6 is derivative at 0
            check("quartic odd first jet",(8*odd(1)-odd(2))/6
                  ==-2*inner(weighted(tuple(grad4(v) for v in vs),ws),h))
            cases+=1
        # arbitrary rational orthogonal mixing in the equal weight channel space
        v=mat([[1],[2],[-3]])
        O=sub(eye(3),scale(Q(2,14),mul(v,adj(v))))
        check("general channel orthogonal",mul(O,adj(O))==eye(3))
        check("general channel fixes collective",all(sum(r)==1 for r in O))
        mixed=tuple(weighted(xs,r) for r in O)
        check("general mixing preserves quadratic response",
              sum_cost(mixed,(1,1,1),h,cost2)==sum_cost(xs,(1,1,1),h,cost2))

    # General cut-reflection criterion across actual rational cuts.
    params=[Q(-2),Q(-1),Q(-1,2),Q(0),Q(1,3),Q(1),Q(3)]
    cuts=[cut_on_plane(t) for t in params]
    cut_cases=0
    nonclosed=0
    for xs in product(cuts,repeat=3):
        ws=(Q(1),Q(2),Q(3))
        b=mean(xs,ws)
        closed=True
        for j in xs:
            v=sub(j,b)
            k=sub(b,v)
            check("input cut",power(j,2)==I and adj(j)==j and tr(j)==0)
            check("actual reflected defect",sub(power(k,2),I)==scale(-2,anti(b,v)))
            check("reflection criterion",(power(k,2)==I)==(anti(b,v)==zero(2)))
            closed=closed and power(k,2)==I
        nonclosed+=not closed
        cut_cases+=1
    check("nonclosed ensembles exist",nonclosed>0)
    # Explicit symmetric-spectrum closed contrast families, with TWO
    # distinct squared blocks, and a non-antipodal weighted triple.
    leg_params=[Q(0),Q(1,5),Q(1,2),Q(2,3),Q(1),Q(2)]
    blind_cases=0
    rr=(I,rotate(Q(2)),rotate(Q(-2)))
    ws=(Q(6,5),Q(1),Q(1))
    check("nonantipodal weighted rotations sum",weighted(rr,ws)==zero(2))
    def cut_block(t,u):
        c=rotate(t)[0][0]; s=rotate(t)[1][0]
        # [[c I,s U],[s U^T,-c I]]
        a=scale(c,I); b=scale(s,u)
        return tuple(r+q for r,q in zip(a,b))+tuple(r+q for r,q in zip(adj(b),scale(-1,a)))
    for t,u in product(leg_params,repeat=2):
        xs=tuple(block_diag(cut_block(t,r),cut_block(u,adj(r))) for r in rr)
        b=mean(xs,ws); vs=tuple(sub(x,b) for x in xs)
        B=sub(eye(8),power(b,2))
        for x,v in zip(xs,vs):
            check("blind input",power(x,2)==eye(8) and tr(x)==0)
            check("blind allowed reflection",power(sub(b,v),2)==eye(8))
            check("blind anticommutation",anti(b,v)==zero(8))
            check("blind common square",power(v,2)==B)
            for k in (1,2,3,4):
                check("odd power factorization",power(v,2*k+1)==mul(v,power(B,k)))
        for k in (1,2,3,4):
            check("blind spectral gradient sums",
                  weighted(tuple(power(v,2*k+1) for v in vs),ws)==zero(8))
        check("blind zero trace",all(tr(v)==0 for v in vs))
        blind_cases+=1
    # Actual trace-constrained Schatten-square failure. Cancel the common
    # irrational factor exactly by using the fourth-trace squares.
    xs=tuple(rank1(4,i) for i in range(3)); ws=(Q(1),Q(1),Q(2))
    b=mean(xs,ws); vs=tuple(sub(j,b) for j in xs)
    check("trace counter mean",b==diag([Q(-1,2),Q(-1,2),0,-1]))
    factors=(7,7,3)
    for v,f in zip(vs,factors):
        check("Schatten denominator",tr(power(v,4))==Q(f*f,8))
        check("trace counter residual",tr(v)==0)
    combined=weighted(tuple(scale(Q(1,f),power(v,3)) for v,f in zip(vs,factors)),ws)
    check("Schatten normalized gradient",combined==diag([Q(8,21)]*3+[0]))
    check("Schatten trace-free gradient",traceless(combined)==diag([Q(2,21)]*3+[Q(-2,7)]))
    check("trace-fibre witness",inner(combined,diag([1,1,1,-3]))==Q(8,7))
    check("nonphysical reflected source",any(power(sub(b,v),2)!=eye(4) for v in vs))

    # Radial binary stationarity directly from gradients of f(d)=d+e*d^2.
    radial_cases=0
    for n,r in [(2,1),(3,1),(4,2),(5,3),(6,1),(6,3)]:
        k=min(r,n-r)
        z=diag([1]*r+[-1]*(n-r))
        for p in params:
            U=eye(n)
            a=[list(row) for row in U]
            W=rotate(p)
            for i in range(k):
                j=r+i
                a[i][i],a[i][j],a[j][i],a[j][j]=W[0][0],W[0][1],W[1][0],W[1][1]
            U=mat(a); j=mul(mul(U,z),adj(U)); delta=sub(z,j)
            d=norm(delta)
            check("radial orbit ends",power(j,2)==eye(n) and tr(j)==tr(z))
            check("radial exchange distance",d==8*k*W[1][0]**2 and 0<=d<=8*k)
            if p==1:
                check("radial maximum rank bound",d==8*k)
            for t,e in product([Q(1,5),Q(1,3),Q(1,2),Q(3,4)],[Q(0),Q(1,7),Q(2)]):
                m=mean((z,j),(1-t,t))
                v1,v2=sub(z,m),sub(j,m)
                grad=lambda v:scale(2*(1+2*e*norm(v)),v)
                g=weighted((grad(v1),grad(v2)),(1-t,t))
                expected=scale(4*e*t*(1-t)*(2*t-1)*d,delta)
                check("radial exact condition",g==expected)
                check("radial stationary boundary",(g==zero(n))==(not e or not d or t==Q(1,2)))
                radial_cases+=1
    # Cayley contrast operations on arbitrary linear odd matrices,
    # with general rectangular cross-block coefficients.
    Z4=diag([1,1,-1,-1]); I4=eye(4)
    def odd4(a,b,c,d):
        x=mat([[a,b],[c,d]])
        return tuple(r+s for r,s in zip(zero(2),scale(-1,adj(x))))+tuple(r+s for r,s in zip(x,zero(2)))
    cayley_cases=0
    for i in range(len(samples)):
        x=samples[i]; y=samples[(i*5+4)%len(samples)]
        a=odd4(x[0][0],x[0][1],x[1][0]+1,x[1][1])
        b=odd4(y[0][0],y[0][1],y[1][0]-1,y[1][1])
        c=sub(scale(2,a),b)
        vs=(a,b,c)
        m=mean(vs,(Q(1),Q(3),Q(2)))
        for A in vs+tuple(sub(scale(2,m),v) for v in vs):
            K=cayley(A,Z4)
            check("Cayley actual short cut",adj(K)==K and power(K,2)==I4 and tr(K)==0)
            check("Cayley contrast recognition inverse",cayley_inv(K,Z4)==A)
            cayley_cases+=1
    for p in vals+params:
        A=scale(p,R); K=cayley(A,Z)
        d=norm(sub(K,Z))
        check("Cayley chord",d==8*p*p/(1+p*p))
        check("Cayley squared coordinate",norm(A)==2*d/(8-d))
        check("normalized Cayley magnitude",4*norm(A)==8*d/(8-d))
        rest_ratio=(1+p*p)**2
        check("rest ratio",rest_ratio==1/(1-d/8)**2)
        check("finite action distinct",(rest_ratio==1)==(p==0))
    return dict(weighted_ensemble_cases=cases,actual_cut_triples=cut_cases,
                nonclosed_cut_triples=nonclosed,blind_spectral_ensembles=blind_cases,
                radial_binary_cases=radial_cases,cayley_short_preparations=cayley_cases)

def main():
    parser=argparse.ArgumentParser()
    for key in PIN:
        parser.add_argument("--"+key+"-source", type=Path, required=True)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    for key,value in PIN.items():
        check("source blob "+key,blob(getattr(args,key+"_source"))==value)
    parent=ROOT.parent.parent/"02-relational-response/NATIVE_ACTION_SELECTION.md"
    check("source blob P5",blob(parent)==LOCAL)
    cases=controls()
    data=dict(theorem="GPIC-P6",source_blobs=PIN|{"P5":LOCAL},cases=cases,
              exact_checks=sum(counts.values()),checks=dict(sorted(counts.items())),
              scope="Finite rational witnesses; written proofs establish general implications. No actual physical measurements.")
    out=(json.dumps(data,indent=2,sort_keys=True)+"\n").encode()
    cert=ROOT/"CERTIFICATE.json"
    if args.check:
        if cert.read_bytes()!=out:
            raise RuntimeError("certificate differs")
    else:
        cert.write_bytes(out)
    print(f"{data['exact_checks']} exact checks; certificate SHA256 {hashlib.sha256(out).hexdigest()}")
if __name__=="__main__":
    main()
