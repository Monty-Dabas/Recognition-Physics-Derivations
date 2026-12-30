#!/usr/bin/env python3
"""Exact rational-complex checks for GPIC-P2 (not empirical validation)."""
import argparse
import hashlib
import json
from dataclasses import dataclass
from fractions import Fraction as R
from pathlib import Path

@dataclass(frozen=True)
class C:
    r: R = R(0)
    i: R = R(0)
    def __post_init__(self):
        object.__setattr__(self, "r", R(self.r))
        object.__setattr__(self, "i", R(self.i))
    def __add__(self, b):
        b = as_c(b)
        return C(self.r+b.r, self.i+b.i)
    __radd__ = __add__
    def __neg__(self):
        return C(-self.r,-self.i)
    def __sub__(self,b):
        return self + -as_c(b)
    def __mul__(self,b):
        b = as_c(b)
        return C(self.r*b.r-self.i*b.i, self.r*b.i+self.i*b.r)
    __rmul__ = __mul__
    def conj(self):
        return C(self.r,-self.i)
    def norm(self):
        return self.r*self.r+self.i*self.i
    def __truediv__(self,b):
        b = as_c(b)
        q = self*b.conj()
        return C(q.r/b.norm(),q.i/b.norm())
    def record(self):
        return [str(self.r),str(self.i)]

def as_c(x):
    return x if isinstance(x,C) else C(x)

I = C(0,1)
def dag(a):
    return [[as_c(x).conj() for x in row] for row in zip(*a)]
def mm(a,b):
    return [[sum((as_c(x)*y for x,y in zip(row,col)),C()) for col in zip(*b)] for row in a]
def add(a,b):
    return [[as_c(x)+y for x,y in zip(u,v)] for u,v in zip(a,b)]
def scale(k,a):
    return [[as_c(x)*k for x in row] for row in a]
def sub(a,b):
    return add(a,scale(-1,b))
def eye(n):
    return [[C(int(i==j)) for j in range(n)] for i in range(n)]
def hs(a,b):
    return sum((as_c(x).conj()*y for u,v in zip(a,b) for x,y in zip(u,v)),C())
def inner(a,b):
    return hs([a],[b])
def outer(a,b):
    return mm([[x] for x in a],[[as_c(x).conj() for x in b]])
def cut(u,z):
    v=[C(1)]+[z*x for x in u]
    d=[C()]+[I*z*x for x in u]
    n=1+z.norm()
    j=sub(scale(C(2)/n,outer(v,v)),eye(len(v)))
    dj=scale(C(2)/n,add(outer(d,v),outer(v,d)))
    return j,dj

def verify():
    checks=0
    def chk(actual,expected,message):
        nonlocal checks
        if actual != expected:
            raise AssertionError(f"{message}: {actual!r} != {expected!r}")
        checks+=1
    edges=[(0,1),(1,2),(2,3),(3,0)]
    # Four observed vertices, one stationary hidden vertex per edge, two springs of weight 2.
    lbh=[[C(-2 if i in edge else 0) for edge in edges] for i in range(4)]
    k=sub(scale(4,eye(4)),mm(mm(lbh,scale(R(1,4),eye(4))),dag(lbh)))
    expected=[[C(2 if i==j else -1 if (i-j)%4 in (1,3) else 0) for j in range(4)] for i in range(4)]
    chk(k,expected,"Schur reduction")
    b=[[k[i//2][j//2]*2 if i%2==j%2 else C() for j in range(8)] for i in range(8)]
    a3,a4=R(3,5),R(4,5)
    e1=[C(1),C()]
    e2=[C(),C(1)]
    cases={
        "real_negative":[e1,[C(a3),C(a4)],e2,[C(a3),C(-a4)]],
        "nonreal":[e1,[C(a3),C(a4)],e2,[C(a3),C(0,a4)]],
        "coincident":[e1,e1,e1,e1],
        "orthogonal_edge":[e1,e2,e2,e1],
    }
    z=[C(R(1,2),R(1,3)),C(R(-2,7),R(3,8)),C(R(2,5),R(-1,6)),C(R(-3,4),R(1,7))]
    records={}
    for name,us in cases.items():
        for u in us:
            chk(inner(u,u),C(1),"unit source direction")
        t=[[us[i//2][i%2] if i//2==j else C() for j in range(4)] for i in range(8)]
        chk(mm(dag(t),t),eye(4),"isometric embedding")
        q=sub(eye(8),mm(t,dag(t)))
        chk(mm(q,q),q,"orthogonal complement projector")
        a=mm(mm(dag(t),b),t)
        f=mm(mm(q,b),t)
        ff=mm(dag(f),f)
        chk(mm(mm(dag(t),mm(b,b)),t),add(mm(a,a),ff),"fourth-order memory")
        # Independent direct full operator projection vs predicted coefficients and leakage.
        for j in range(4):
            chk(ff[j][j],C(sum((4*k[i][j].norm()*(1-inner(us[i],us[j]).norm()) for i in range(4) if i!=j),R(0))),"leakage")
            for i in range(4):
                chk(a[i][j],2*k[i][j]*inner(us[i],us[j]),"projected coupling")
        w=C(1)
        mags=[]
        for i,j in edges:
            c=inner(us[i],us[j])
            w=w*c
            mags.append(str(c.norm()))
            ji,dji=cut(us[i],z[i])
            jj,djj=cut(us[j],z[j])
            chk(mm(ji,ji),eye(3),"cut involution")
            chk(mm(jj,jj),eye(3),"cut involution")
            diff=sub(ji,jj)
            ni,nj=z[i].norm(),z[j].norm()
            den=(1+ni)*(1+nj)
            wpair=z[i].conj()*z[j]*c
            # V=kappa*||Ji-Jj||_HS^2, kappa=1.
            predicted=8*(ni+nj+ni*nj*(1-c.norm())-2*wpair.r)/den
            chk(hs(diff,diff),C(predicted),"exact nonlinear potential")
            chk(hs(diff,dji)*2,C(-16*wpair.i/den),"phase derivative at i")
            chk(hs(diff,djj)*(-2),C(16*wpair.i/den),"phase derivative at j")
        records[name]={"cycle_product":w.record(),"edge_overlap_squared":mags,
                       "leakage_squared":[str(ff[j][j].r) for j in range(4)]}
        if name=="real_negative":
            chk(w,C(R(-144,625)),"real negative loop")
        if name=="nonreal":
            chk(w,C(0,R(144,625)),"nonreal loop")
            chk(records[name]["edge_overlap_squared"],records["real_negative"]["edge_overlap_squared"],"equal edge magnitudes")
            chk(records[name]["leakage_squared"],["128/25","4","72/25","4"],"nonzero leakage fixture")
        if name=="coincident":
            chk(ff,scale(0,eye(4)),"closed marked sector")
            chk(w,C(1),"flat loop")
        if name=="orthogonal_edge":
            chk(a[0][1],C(),"invisible orthogonal edge")
            if ff[0][0].r <= 0:
                raise AssertionError("orthogonal edge still leaks")
            checks+=1
    return {"schema":"GPIC-P2-exact-v1","checks":checks,"cases":records,
            "scope":"finite rational source controls; not physical validation"}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--rcd-source",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--write",action="store_true")
    args=p.parse_args()
    data=args.rcd_source.read_bytes()
    blob=hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
    if blob!="031de9a841b90dd643bc93e3e60a2ae066ea8f9d":
        raise SystemExit("RCD source blob mismatch: "+blob)
    report=verify()
    report["rcd_source_git_blob"]=blob
    out=json.dumps(report,indent=2,sort_keys=True)+"\n"
    dest=Path(__file__).with_name("CERTIFICATE.json")
    if args.write:
        dest.write_text(out,encoding="utf-8")
    elif dest.read_text(encoding="utf-8")!=out:
        raise SystemExit("certificate mismatch")
    print(f"GPIC-P2 PASS: {report['checks']} exact checks; SHA256 {hashlib.sha256(out.encode()).hexdigest()}")

if __name__=="__main__":
    main()
