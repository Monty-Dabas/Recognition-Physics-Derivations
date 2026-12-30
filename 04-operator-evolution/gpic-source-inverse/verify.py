#!/usr/bin/env python3
"""Exact, finite GPIC-P4 controls from the unrestricted RCD rest equation."""
import argparse
import hashlib
import importlib.util
import json
import math
import sys
from fractions import Fraction as R
from pathlib import Path

HERE=Path(__file__).resolve().parent
P3=HERE.parent/"gpic-adaptive"/"verify.py"
spec=importlib.util.spec_from_file_location("gpic_p3_exact",P3)
p3=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=p3
spec.loader.exec_module(p3)
p2=p3.p2
C,eye,dag,mm,add,sub,scale,inner,outer,hs=p2.C,p2.eye,p2.dag,p2.mm,p2.add,p2.sub,p2.scale,p2.inner,p2.outer,p2.hs
zeros,rank,project,powmat=p3.zeros,p3.rank,p3.project,p3.powmat
I=C(0,1)

def blob(path):
    a=path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(a)).encode()+b"\0"+a).hexdigest()

def cut(u,z):
    v=[C(1)]+[z*x for x in u]
    return sub(scale(C(2)/(1+z.norm()),outer(v,v)),eye(len(v)))

def radial_tangent(u,r):
    v=[C(1)]+[C(r)*x for x in u]
    d=[C()]+u
    n=1+r*r
    return sub(scale(C(2)/n,add(outer(d,v),outer(v,d))),
               scale(C(4*r)/(n*n),outer(v,v)))

def exact_sqrt(x):
    if x<0:raise ValueError("negative discriminant")
    n,d=math.isqrt(x.numerator),math.isqrt(x.denominator)
    if n*n!=x.numerator or d*d!=x.denominator:
        raise ValueError("nonrational root: outside rational fixture evaluator")
    return R(n,d)

def decode(b,q):
    if b<0 or b*b<4*q.norm():
        raise ValueError("outside overlap cone")
    if b==0:
        return R(0),None
    rho=(b+exact_sqrt(b*b-4*q.norm()))/2
    return rho,q/rho

def contrasts(read,r,t):
    if r<=0 or r==1 or t<=0:raise ValueError("singular probe radius")
    a0,ap,am,ai,ami=read
    even=(ap+am)/2
    if even!=(ai+ami)/2:raise ValueError("inconsistent quadrature averages")
    b=(even-a0)*(1+t*t)/(2*r*t*t)
    f=(1+t*t)/(2*t*(1-r*r))
    q=C((ap-am)*f/2,-(ai-ami)*f/2)
    return b,q

def lap(n,weights):
    k=zeros(n,n)
    for (i,j),w in weights.items():
        k[i][i]=k[i][i]+C(w);k[j][j]=k[j][j]+C(w)
        k[i][j]=k[i][j]-C(w);k[j][i]=k[j][i]-C(w)
    return k

def operator(weights,m,us):
    n,d=len(m),len(us[0]);root=[exact_sqrt(R(x)) for x in m]
    K=lap(n,weights)
    L=[[K[i][j]*2/(root[i]*root[j]) for j in range(n)] for i in range(n)]
    B=[[L[i//d][j//d] if i%d==j%d else C() for j in range(n*d)] for i in range(n*d)]
    T=[[us[i//d][i%d] if i//d==j else C() for j in range(n)] for i in range(n*d)]
    return L,B,T

def verify():
    checks=0
    def ck(a,b,label):
        nonlocal checks
        if a!=b:raise AssertionError(f"{label}: {a!r} != {b!r}")
        checks+=1
    def rejects(f,label):
        nonlocal checks
        try:f()
        except ValueError:checks+=1;return
        raise AssertionError("required refusal: "+label)
    a,b=R(3,5),R(4,5)
    e1=[C(1),C()];e2=[C(),C(1)]
    cases=[
      ("mixed_complex_cycle",[e1,[C(a),C(0,b)],e2,[C(-a),C(b)]],
       [R(1),R(4),R(9),R(16)],{(0,1):R(2,3),(1,2):R(3,4),(2,3):R(5,6),(0,3):R(7,8),(0,2):R(4,7)}),
      ("coincident_path",[e1,e1,e1],[R(4),R(1),R(9)],{(0,1):R(3,2),(1,2):R(2,5)}),
      ("marked_orthogonal_path",[e1,e2,[C(a),C(b)]],[R(1),R(9),R(4)],{(0,1):R(1),(1,2):R(5,3)}),
      ("negative_rephase_triangle",[e1,[C(-1),C()],[C(0,a),C(b)]],
       [R(1),R(4),R(1)],{(0,1):R(2),(1,2):R(3),(0,2):R(5)}),
    ]
    records={}
    def response(us,m,w,i,j,r,z):
        n=len(m)
        # Other cuts deliberately not all aligned: verify cancellation in a fixed background.
        positions=[C(R(k+1,7),R((-1)**k,11)) for k in range(n)]
        positions[i]=C(r);positions[j]=z
        J=[cut(u,y) for u,y in zip(us,positions)]
        D=radial_tangent(us[i],r)
        ck(mm(J[i],J[i]),eye(len(D)),"cut involution")
        ck(add(mm(D,J[i]),mm(J[i],D)),zeros(len(D),len(D)),"radial tangency")
        ck(hs(D,D),C(8)/(1+r*r)**2,"radial metric")
        # Unrestricted RCD: G'= -sum kappa[J_i,J_k]/m_i; J''=G'J_i at rest.
        Gdot=zeros(len(D),len(D))
        for k in range(n):
            if k==i:continue
            wij=w.get(tuple(sorted((i,k))),R(0))
            Gdot=add(Gdot,scale(-wij/m[i],sub(mm(J[i],J[k]),mm(J[k],J[i]))))
        Jdd=mm(Gdot,J[i])
        ck(Jdd,dag(Jdd),"Hermitian acceleration")
        val=hs(D,Jdd)/hs(D,D)
        ck(val.i,R(0),"real radial response")
        return val.r
    probes=0
    for name,us,m,w in cases:
        n=len(m);rec={}
        for u in us:ck(inner(u,u),C(1),"unit mark")
        L,B,T=operator(w,m,us)
        # Independent zero projection via exact range complement.
        pzero=sub(eye(len(B)),project(B))
        ck(mm(B,pzero),zeros(len(B),len(B)),"zero-mode invariant")
        ck(mm(pzero,pzero),pzero,"zero-mode projector")
        Z=mm(dag(T),mm(pzero,T))
        p=[Z[i][i].r for i in range(n)]
        ck(p,[v/sum(m) for v in m],"relative inertia from zero sector")
        ck(sum(p),R(1),"normalized connected masses")
        root=[exact_sqrt(x) for x in m]
        Zraw=[[Z[i][j]*root[j]/root[i] for j in range(n)] for i in range(n)]
        ck([Zraw[i][i].r for i in range(n)],p,"raw zero diagonal no mass normalization")
        raw_m1=mm(dag(T),mm(B,T))
        for i in range(n):
            for j in range(n):
                ck(Z[i][j]/exact_sqrt(p[i]*p[j]),inner(us[i],us[j]),"marked Gram inverse")
                ck(Zraw[i][j]/p[j],inner(us[i],us[j]),"raw marked Gram inverse")
                if i!=j:
                    ck(raw_m1[i][j]*root[j]/root[i],inner(us[i],us[j])*(-2*w.get(tuple(sorted((i,j))),R(0))/m[i]),"raw first moment")
        for i in range(n):
            for j in range(n):
                if i==j:continue
                c=inner(us[i],us[j]);rho=w.get(tuple(sorted((i,j))),R(0))/m[i]
                # Test both inside and outside unit chart radius, unequal prepared magnitudes.
                r,t=(R(1,2),R(2,3)) if (i+j)%2 else (R(3,2),R(3,5))
                vals=[response(us,m,w,i,j,r,z) for z in [C(),C(t),C(-t),I*t,-I*t]]
                probes+=len(vals)
                bb,q=contrasts(vals,r,t)
                ck(bb,rho*(1+c.norm()),"even nonlinear coefficient")
                ck(q,c*rho,"odd nonlinear coefficient")
                rr,cc=decode(bb,q)
                ck(rr,rho,"unique larger-root amplitude")
                ck(cc,c if rho else None,"phase or no-edge branch")
                ck(bb*bb-4*q.norm(),rho*rho*(1-c.norm())**2,"discriminant")
                # Joint common rescaling of all masses and stiffnesses leaves observed cuts unchanged.
                if j==(i+1)%n:
                    factor=R(7,3)
                    scaled=[response(us,[factor*v for v in m],{e:factor*k for e,k in w.items()},i,j,r,z)
                            for z in [C(),C(t),C(-t),I*t,-I*t]]
                    probes+=len(scaled)
                    ck(scaled,vals,"absolute scale invisible")
                rec[(i,j)]=(rr,cc)
        for i in range(n):
            for j in range(i+1,n):
                x,c=rec[(i,j)];y,d=rec[(j,i)]
                ck(bool(x),bool(y),"reciprocal support")
                if x:
                    ck(x/y,m[j]/m[i],"relative inertia via reciprocal nonlinear response")
                    ck(c,d.conj(),"conjugate phase")
        for i in range(n):
            for j in range(i+1,n):
                for k in range(j+1,n):
                    if all(rec[e][0] for e in [(i,j),(j,k),(k,i)]):
                        ratio=R(1)
                        for u,v in [(i,j),(j,k),(k,i)]:ratio*=rec[(u,v)][0]/rec[(v,u)][0]
                        ck(ratio,R(1),"mass cycle")
        # Reconstruct masses from inferred rates alone, then normalized graph.
        recovered={0:R(1)}
        while len(recovered)<n:
            old=len(recovered)
            for i in list(recovered):
                for j in range(n):
                    if j not in recovered and rec[(i,j)][0]:
                        recovered[j]=recovered[i]*rec[(i,j)][0]/rec[(j,i)][0]
            if len(recovered)==old:raise AssertionError("unconnected test graph")
        total=sum(recovered.values())
        ck([recovered[i]/total for i in range(n)],p,"rate-only mass reconstruction")
        recovered_weights={(i,j): recovered[i]*rec[(i,j)][0]/total
                           for i in range(n) for j in range(i+1,n) if rec[(i,j)][0]}
        ck(recovered_weights,{e:x/sum(m) for e,x in w.items()},"rate-only normalized graph")
        records[name]={"vertices":n,"edges":len(w),"normalized_masses":[str(x) for x in p],
          "orthogonal_positive_edges":sum(1 for (i,j) in w if not inner(us[i],us[j]).norm()),
          "ordered_pair_inverses":n*(n-1)}
    # Same all-depth linear marked response, different labeled cycle couplings.
    n=4
    us=[[C(int(i==j)) for j in range(n)] for i in range(n)]
    wA={e:R(1) for e in [(0,1),(1,2),(2,3),(0,3)]}
    wB={e:R(1) for e in [(0,2),(1,2),(1,3),(0,3)]}
    lA,BA,T=operator(wA,[R(1)]*n,us);lB,BB,_=operator(wB,[R(1)]*n,us)
    ck(lA==lB,False,"distinct marked graphs")
    ck(rank(lA),3,"connected first cycle");ck(rank(lB),3,"connected second cycle")
    XA=T;XB=T
    for k in range(2*n):
        ck(mm(dag(T),XA),mm(dag(T),XB),"same linear marked power")
        XA=mm(BA,XA);XB=mm(BB,XB)
    # Actual nonlinear response resolves one differing edge.
    r,t=R(1,2),R(2,3)
    reads=[]
    for w in [wA,wB]:
        vals=[response(us,[R(1)]*n,w,0,1,r,z) for z in [C(),C(t),C(-t),I*t,-I*t]]
        probes+=len(vals)
        rr,cc=decode(*contrasts(vals,r,t));reads.append((rr,cc))
    ck(reads,[(R(1),C()),(R(0),None)],"nonlinear separates all-depth linear collision")
    # At r=1 odd signal vanishes even for phase-bearing pair.
    us=[e1,[C(a),C(0,b)]]
    vals=[response(us,[R(1),R(4)],{(0,1):R(2)},0,1,R(1),z) for z in [C(),C(t),C(-t),I*t,-I*t]]
    probes+=len(vals)
    ck(vals[1:], [vals[1]]*4,"r=1 phase blindness")
    rejects(lambda:contrasts(vals,R(1),t),"singular radius")
    rejects(lambda:decode(R(-1),C()),"negative even coefficient")
    rejects(lambda:decode(R(1),C(1)),"invalid cone")
    rejects(lambda:decode(R(0),C(1)),"zero even nonzero odd")
    rejects(lambda:contrasts([R(0),R(1),R(1),R(2),R(2)],R(1,2),t),"mismatched even tests")
    ck(decode(R(2),C(1)),(R(1),C(1)),"double root")
    # Local pair admissibility != joint Gram. Unit overlaps +1,+1,-1 are inconsistent.
    bad=[[C(1),C(1),C(-1)],[C(1),C(1),C(1)],[C(-1),C(1),C(1)]]
    v=[[C(1)],[C(-1)],[C(1)]]
    ck(mm(dag(v),mm(bad,v)),[[C(-3)]],"joint Gram nonpositive witness")
    return {"schema":"GPIC-P4-exact-v1","checks":checks,"rest_probes":probes,"cases":records,
            "linear_collision":{"identical_marked_powers":2*n,"different_edge_rho":[str(x[0]) for x in reads]},
            "scope":"finite rational-complex response inverse; not empirical source selection"}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--rcg-source",type=Path,required=True)
    p.add_argument("--rcd-source",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--check",action="store_true")
    args=p.parse_args()
    repo=HERE.parents[1]
    pins={
       "RCG":(args.rcg_source,"81c0568a6662c13cd957f0ccd3255ab525c93c0d"),
       "RCD":(args.rcd_source,"031de9a841b90dd643bc93e3e60a2ae066ea8f9d"),
       "GPIC-P2":(repo/"02-relational-response/NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md","65a603c5de7cb6df4812c50c2d0e6098099dffee"),
       "GPIC-P3":(repo/"02-relational-response/NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md","bf0a34320b3ba2f4a4616b49a6c8bda884149595"),
       "GPIC-P2-verifier":(HERE.parent/"gpic-phase"/"verify.py","589d2391112d3bf4b26548f77f70a32d8ee43ff2"),
       "GPIC-P3-verifier":(P3,"6d8aef0599abd0ead9049bc8062e3aa4ffce0dfa")}
    for name,(path,expected) in pins.items():
        if blob(path)!=expected:raise SystemExit("source blob mismatch: "+name)
    report=verify();report["source_git_blobs"]={name:expected for name,(_,expected) in pins.items()}
    out=json.dumps(report,indent=2,sort_keys=True)+"\n"
    dest=HERE/"CERTIFICATE.json"
    if args.write:dest.write_text(out,encoding="utf-8")
    elif dest.read_text(encoding="utf-8")!=out:raise SystemExit("certificate mismatch")
    print(f"GPIC-P4 PASS: {report['checks']} exact checks; {report['rest_probes']} rest probes; SHA256 {hashlib.sha256(out.encode()).hexdigest()}")
if __name__=="__main__":main()
