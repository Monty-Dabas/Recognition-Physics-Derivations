#!/usr/bin/env python3
"""Exact finite controls for GPIC-P3. No empirical or continuum claim."""
import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from fractions import Fraction as R

HERE=Path(__file__).resolve().parent
P2=HERE.parent/"gpic-phase"/"verify.py"
spec=importlib.util.spec_from_file_location("gpic_p2_exact",P2)
p2=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=p2
spec.loader.exec_module(p2)
C,eye,dag,mm,add,sub,scale,inner=p2.C,p2.eye,p2.dag,p2.mm,p2.add,p2.sub,p2.scale,p2.inner

def zeros(n,m): return [[C() for _ in range(m)] for _ in range(n)]
def hcat(parts): return [sum((list(a[i]) for a in parts),[]) for i in range(len(parts[0]))]
def cols(a,ids): return [[row[j] for j in ids] for row in a]
def block(rows): return sum((hcat(row) for row in rows),[])
def pivots(a):
    a=[list(row) for row in a]
    nr,nc=len(a),len(a[0])
    r=0; out=[]
    for j in range(nc):
        k=next((k for k in range(r,nr) if a[k][j].norm()),None)
        if k is None: continue
        a[r],a[k]=a[k],a[r]
        p=a[r][j]
        a[r]=[v/p for v in a[r]]
        for k in range(r+1,nr):
            if a[k][j].norm():
                f=a[k][j]
                a[k]=[x-f*y for x,y in zip(a[k],a[r])]
        out.append(j);r+=1
        if r==nr: break
    return out
def rank(a): return len(pivots(a))
def inv(a):
    n=len(a); b=hcat([a,eye(n)])
    for j in range(n):
        k=next(k for k in range(j,n) if b[k][j].norm())
        b[j],b[k]=b[k],b[j];p=b[j][j]
        b[j]=[x/p for x in b[j]]
        for k in range(n):
            if k!=j:
                f=b[k][j];b[k]=[x-f*y for x,y in zip(b[k],b[j])]
    return [row[n:] for row in b]
def powmat(a,k):
    b=eye(len(a))
    for _ in range(k): b=mm(a,b)
    return b
def gram(a): return mm(dag(a),a)
def project(a):
    ids=pivots(a)
    if not ids: return zeros(len(a),len(a))
    k=cols(a,ids)
    return mm(mm(k,inv(gram(k))),dag(k))
def blob(p):
    data=p.read_bytes()
    return hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()

def verify():
    checks=0
    def ck(a,b,label):
        nonlocal checks
        if a!=b: raise AssertionError(f"{label}: {a!r} != {b!r}")
        checks+=1
    def truth(a,label): ck(bool(a),True,label)
    e1=[C(1),C()]
    e2=[C(),C(1)]
    a,b=R(3,5),R(4,5)
    cycle=[[C(4 if i==j else -2 if (i-j)%4 in (1,3) else 0) for j in range(4)] for i in range(4)]
    path=[[C(v) for v in row] for row in [[2,-2,0],[-2,4,-2],[0,-2,2]]]
    # 2 M^(-1/2) K M^(-1/2) for m=(1,4,9) on same weighted path.
    masspath=[[path[i][j]/((i+1)*(j+1)) for j in range(3)] for i in range(3)]
    cases=[
        ("cycle_negative",cycle,[e1,[C(a),C(b)],e2,[C(a),C(-b)]],[0,4,8]),
        ("cycle_nonreal",cycle,[e1,[C(a),C(b)],e2,[C(a),C(0,b)]],[0,4,8]),
        ("cycle_coincident",cycle,[e1]*4,[0,4,8]),
        ("cycle_orthogonal",cycle,[e1,e2,e2,e1],[0,4,8]),
        ("path_mixed",path,[e1,[C(a),C(0,b)],e2],[0,2,6]),
        ("path_coincident",path,[e1]*3,[0,2,6]),
        ("path_unequal_mass",masspath,[e1,[C(a),C(b)],e2],None),
    ]
    records={}
    for name,l,us,eigs in cases:
        n=len(l); dim=2*n
        B=[[l[i//2][j//2] if i%2==j%2 else C() for j in range(dim)] for i in range(dim)]
        T=[[us[i//2][i%2] if i//2==j else C() for j in range(n)] for i in range(dim)]
        ck(gram(T),eye(n),"marked isometry")
        P=mm(T,dag(T)); Q=sub(eye(dim),P)
        powers=[T]
        for _ in range(2*dim+3): powers.append(mm(B,powers[-1]))
        mom=[mm(dag(T),w) for w in powers]
        profile=[]; defects=[]
        for r in range(dim):
            kr=hcat(powers[:r+1]); H=block([[mom[i+j] for j in range(r+1)] for i in range(r+1)])
            ck(H,gram(kr),"direct Hankel Gram")
            d=rank(kr);ck(rank(H),d,"Hankel rank")
            profile.append(d)
            pr=project(kr); qr=sub(eye(dim),pr)
            ck(mm(pr,pr),pr,"adaptive projector")
            old=mm(mm(pr,B),pr)
            v=hcat([kr,mm(B,kr)])
            next_d=rank(v)
            for k in range(2*r+2):
                ck(mm(dag(T),mm(powmat(old,k),T)),mom[k],"old response agreement")
            leakage=mm(qr,powers[r+1])
            delta=sub(mom[2*r+2],mm(dag(T),mm(powmat(old,2*r+2),T)))
            ck(delta,gram(leakage),"first missing response")
            inc=rank(delta);ck(inc,next_d-d,"missing layer rank")
            defects.append(inc)
            E=mm(mm(qr,B),pr)
            ck(rank(E),inc,"source selected adaptive increment")
            comm=sub(mm(B,pr),mm(pr,B))
            ck(comm,sub(E,dag(E)),"observer commutator")
            ck(p2.hs(comm,comm),p2.hs(E,E)*2,"observer amplitude")
            # Reconstruct on independent columns using solely H,Hplus blocks.
            ids=pivots(kr)
            hp=block([[mom[i+j+1] for j in range(r+1)] for i in range(r+1)])
            G=cols([H[i] for i in ids],ids)
            S=cols([hp[i] for i in ids],ids)
            L=mm(inv(G),S); basis=cols(kr,ids)
            ck(G,gram(basis),"quotient metric")
            ck(mm(basis,L),mm(pr,mm(B,basis)),"moment inverse")
            # Verify all original coefficient relations descend.
            ck(mm(dag(kr),mm(B,kr)),hp,"shifted Hankel")
            if inc==0:
                ck(mm(B,basis),mm(basis,L),"terminal invariance")
                break
        d=profile[-1]
        F=mm(mm(Q,B),T); Hc=mm(mm(Q,B),Q)
        fwords=[F]
        for _ in range(dim):fwords.append(mm(Hc,fwords[-1]))
        hidden=hcat(fwords); h=rank(hidden)
        ck(h,d-n,"minimal hidden rank")
        hidden_gram=gram(hidden)
        ck(rank(hidden_gram),h,"hidden Hankel rank")
        ck(project(hcat([T,hidden])),pr,"hidden and visible full closure")
        # Direct reduction of the complementary kernel moments.
        ph=project(hidden); Ch=mm(mm(ph,Hc),ph)
        for k in range(dim+1):
            ck(mm(dag(F),mm(powmat(Hc,k),F)),mm(dag(F),mm(powmat(Ch,k),F)),"hidden moment collapse")
        spectral=None
        if eigs:
            Es=[]
            for lam in eigs:
                E=eye(n)
                for mu in eigs:
                    if mu!=lam:
                        E=mm(E,scale(C(1)/C(lam-mu),sub(l,scale(mu,eye(n)))))
                Es.append(E)
                ck(mm(E,E),E,"spectral idempotent")
                ck(mm(l,E),scale(lam,E),"spectral operator identity")
            ck(sum_mats(Es),eye(n),"spectral resolution")
            weights=[]
            for j,E in enumerate(Es):
                EB=[[E[i//2][k//2] if i%2==k%2 else C() for k in range(dim)] for i in range(dim)]
                W=mm(dag(T),mm(EB,T));weights.append(W)
                expected=[[E[i][k]*inner(us[i],us[k]) for k in range(n)] for i in range(n)]
                ck(W,expected,"phase-weight Hadamard law")
                ck(rank(W),rank(mm(EB,T)),"visible spectral rank")
                for E2 in Es[:j]: ck(mm(E,E2),zeros(n,n),"spectral orthogonality")
            spectral=[rank(W) for W in weights]
            ck(sum(spectral),d,"spectral closure rank")
            ck(spectral[0],rank([[u[j] for u in us] for j in range(2)]),"connected zero-sector")
            for k in range(2*dim+2):
                ck(sum_mats([scale(lam**k,w) for lam,w in zip(eigs,weights)]),mom[k],"full spectral response")
        records[name]={"retained_ranks":profile,"next_defect_ranks":defects,"hidden_dimension":h,"spectral_ranks":spectral}
    ck(records["cycle_coincident"]["hidden_dimension"],0,"closed control")
    truth(records["cycle_nonreal"]["hidden_dimension"]>0,"nonreal cycle leaks")
    ck(records["cycle_negative"]["spectral_ranks"][0],2,"real negative loop zero rank")
    ck(records["cycle_nonreal"]["spectral_ranks"][0],2,"nonreal loop zero rank")
    seed=[[C(1)],[C()]]
    def collision(a):
        B=[[C(2),C(1)],[C(1),C(a)]]
        return [mm(dag(seed),mm(powmat(B,k),seed))[0][0].r for k in range(4)]
    x=collision(2);y=collision(3)
    ck(x[:3],y[:3],"even-order collision")
    ck(x,[R(1),R(2),R(5),R(14)],"first odd read A")
    ck(y,[R(1),R(2),R(5),R(15)],"first odd read B")
    return {"schema":"GPIC-P3-exact-v1","checks":checks,"cases":records,
            "odd_order_collision":[[str(a) for a in x],[str(a) for a in y]],
            "scope":"finite rational-complex controls, not empirical physical-law selection"}

def sum_mats(a):
    r=zeros(len(a[0]),len(a[0][0]))
    for m in a:r=add(r,m)
    return r

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--aeg-source",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--check",action="store_true")
    args=p.parse_args()
    pins={"AEG":(args.aeg_source,"ff32b4ed52bf9b29ab86c19ff091b7d08b285902"),
          "GPIC-P2":(HERE.parents[1]/"02-relational-response"/"NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md","65a603c5de7cb6df4812c50c2d0e6098099dffee"),
          "GPIC-P2-verifier":(P2,"589d2391112d3bf4b26548f77f70a32d8ee43ff2")}
    for name,(path,expected) in pins.items():
        if blob(path)!=expected:raise SystemExit("Source blob mismatch: "+name)
    report=verify();report["source_git_blobs"]={name:expected for name,(_,expected) in pins.items()}
    out=json.dumps(report,indent=2,sort_keys=True)+"\n"
    dest=HERE/"CERTIFICATE.json"
    if args.write:dest.write_text(out,encoding="utf-8")
    elif dest.read_text(encoding="utf-8")!=out:raise SystemExit("Certificate mismatch")
    print(f"GPIC-P3 PASS: {report['checks']} exact checks; SHA256 {hashlib.sha256(out.encode()).hexdigest()}")
if __name__=="__main__": main()
