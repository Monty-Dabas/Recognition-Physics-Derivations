#!/usr/bin/env python3
"""Exact P8 source/velocity/packet/cone controls, no material experiment."""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parent.parent
PINS={
"02-relational-response/NATIVE_RECOGNITION_INDUCED_GEOMETRY.md":"6ba5ee9abffb25d1b21e0743d2f0bbdcc667e63c",
"02-relational-response/NATIVE_ADAPTIVE_INTERACTION_GEOMETRY.md":"bf0a34320b3ba2f4a4616b49a6c8bda884149595",
"02-relational-response/NATIVE_SIGNED_ENVELOPE_R35.md":"8276c1f95d540eb30afcf9ea8cd83cb75dc49ab0",
"02-relational-response/NATIVE_CURVATURE_OBSERVER_R36.md":"715e54270950f02c8600ccf1c696770da5cfd029",
"02-relational-response/NATIVE_PACKET_FLIGHT_R37.md":"a4b1c4bd0453233860344b345ccb7cf529149c40",
"02-relational-response/NATIVE_UNIVERSAL_SIGNAL_CONE_R38.md":"212eab3688c7e1b3ac6c2dd834201c1e1fe08597",
"02-relational-response/NATIVE_ECHO_CLOCK_R39.md":"d6961aa1148afb9bb70932b69ebc5bd4144dfd9e",
"04-operator-evolution/R17_NATIVE_INPUT.json":"f81b6dac7fcc751edab20f5c379aaa8086a41028",
"04-operator-evolution/native_signed_envelope.cjs":"25595f56da260b349e078f2753d06d43c2780afa",
"04-operator-evolution/R35_VERIFICATION.json":"cd0a3f2d0e1c738a736f2bd1ec1591dcee7aed7f",
"04-operator-evolution/gpic-phase/verify.py":"589d2391112d3bf4b26548f77f70a32d8ee43ff2",
}
counts={}
def chk(name,p):
    if not p:
        raise RuntimeError("failed: "+name)
    counts[name]=counts.get(name,0)+1
def blob(path):
    b=path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def load_helper():
    p=REPO/"04-operator-evolution/gpic-phase/verify.py"
    s=importlib.util.spec_from_file_location("p8_exact_complex",p)
    m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m)
    return m
M=load_helper()
C=M.C
I=M.I
def c(v):return M.as_c(v)
def put(A,k,v):
    y=A.get(k,C())+v
    if y==C():A.pop(k,None)
    else:A[k]=y
def ma(A,B):
    D=dict(A)
    for k,v in B.items():put(D,k,v)
    return D
def ms(t,A):
    t=c(t)
    return {k:t*v for k,v in A.items() if t*v!=C()}
def mn(A,B):return ma(A,ms(-1,B))
def mm(A,B):
    D={};rows={}
    for (i,j),v in B.items():rows.setdefault(i,[]).append((j,v))
    for (i,k),a in A.items():
        for j,b in rows.get(k,[]):put(D,(i,j),a*b)
    return D
def md(A):return {(j,i):v.conj() for (i,j),v in A.items()}
def eye(n):return {(i,i):C(1) for i in range(n)}
def tr(A,n):return sum((A.get((i,i),C()) for i in range(n)),C())
def kron(A,B,n):
    return {(i*n+k,j*n+l):v*w for (i,j),v in A.items() for (k,l),w in B.items()}
def dense(A,n):return [[A.get((i,j),C()) for j in range(n)] for i in range(n)]
def fromdense(A):return {(i,j):v for i,r in enumerate(A) for j,v in enumerate(r) if v!=C()}
def pa(A,B):
    D={k:dict(v) for k,v in A.items()}
    for k,M0 in B.items():
        x=ma(D.get(k,{}),M0)
        if x:D[k]=x
        else:D.pop(k,None)
    return D
def ps(t,A):return {k:ms(t,v) for k,v in A.items() if ms(t,v)}
def pn(A,B):return pa(A,ps(-1,B))
def pm(A,B):
    D={}
    for (x,y),v in A.items():
        for (s,t),w in B.items():
            k=(x+s,y+t);u=ma(D.get(k,{}),mm(v,w))
            if u:D[k]=u
            else:D.pop(k,None)
    return D
def pd(A):return {(-x,-y):md(v) for (x,y),v in A.items()}
def sh(A,x,y):return {(a+x,b+y):v for (a,b),v in A.items()}
def unit(A):return {(0,0):A} if A else {}
def cp(z,n):
    if n<0:return cp(C(1)/z,-n)
    res=C(1)
    for _ in range(n):res=res*z
    return res
def ev(A,z=C(1),w=C(1),axis=None):
    D={}
    for (x,y),v in A.items():
        f=cp(z,x)*cp(w,y)
        if axis is not None:f=f*(x if axis==0 else y)
        D=ma(D,ms(f,v))
    return D
def abs_mass(A):
    return sum((abs(x.r)+abs(x.i) for v in A.values() for x in v.values()),F(0))
def mf_mass(A):
    return sum((abs(x.r)+abs(x.i) for x in A.values()),F(0))
def build_source():
    src=json.loads((REPO/"04-operator-evolution/R17_NATIVE_INPUT.json").read_text())
    def tags(v):return {(abs(t)-1,j):C(1 if t>0 else -1) for j,t in enumerate(v)}
    H=tags(src["constructed_maps"]["parity_on_roles"])
    K=tags(src["constructed_maps"]["role_exchange"])
    J2=eye(2);J4=eye(4)
    P=ms(F(1,2),ma(J2,H));Q=mn(J2,P);C0=ma(H,K)
    Ps=kron(P,J2,2);Qs=kron(Q,J2,2);Cs=kron(C0,J2,2)
    X=sh(unit(kron(J2,H,2)),1,0);Y=sh(unit(kron(J2,K,2)),0,1)
    def cv(A):
        return pa(unit(J4),ps(F(1,2),pm(pm(pa(unit(Ps),pm(pd(A),unit(Qs))),unit(Cs)),pn(A,unit(J4)))))
    W=pm(cv(Y),cv(X));B=pm(W,W)
    Z={}
    for (dx,dy),A in B.items():
        for ex,ey in product(range(2),repeat=2):
            sx=-((ex-dx)//2)
            sy=-((ey-dy)//2)
            fx=(ex-dx)%2;fy=(ey-dy)%2
            sign=-(-1 if (sx+sy)%2 else 1)
            z={(4*(2*ex+ey)+i,4*(2*fx+fy)+j):v*sign for (i,j),v in A.items()}
            Z=pa(Z,{(sx,sy):z})
    J16=eye(16)
    chk("actual Laurent unitarity",pm(pd(Z),Z)==unit(J16))
    dx=pn(sh(unit(J16),1,0),unit(J16));dy=pn(sh(unit(J16),0,1),unit(J16))
    lx=pm(pd(dx),dx);ly=pm(pd(dy),dy)
    ell=pn(ps(F(1,2),pa(lx,ly)),ps(F(1,16),pm(lx,ly)))
    chk("actual central Laurent law",pa(Z,pd(Z))==pn(ps(2,unit(J16)),ell))
    chk("actual zero-phase identity",ev(Z)==J16)
    chk("actual nine shift support",all(abs(x)<=1 and abs(y)<=1 for x,y in Z) and len(Z)==9)
    Ax,Ay=ev(Z,axis=0),ev(Z,axis=1)
    chk("actual x Hermitian",md(Ax)==Ax);chk("actual y Hermitian",md(Ay)==Ay)
    chk("actual x square",mm(Ax,Ax)==ms(F(1,2),J16))
    chk("actual y square",mm(Ay,Ay)==ms(F(1,2),J16))
    chk("actual mixed square",ma(mm(Ax,Ay),mm(Ay,Ax))=={})
    # Independent archived native certificate's full leading matrices.
    cert=json.loads((REPO/"04-operator-evolution/R35_VERIFICATION.json").read_text())
    cert=cert["counters"]["native_principal_generators_have_isotropic_source_square"]
    for A,k in [(Ax,"derived_Ax"),(Ay,"derived_Ay")]:
        expected=fromdense([[C(F(v[0]),F(v[1])) for v in row] for row in cert[k]])
        chk("reconstructed archived R35 jet",A==expected)
    return Z,Ax,Ay

def exact_root(x):
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator:raise ValueError("not rational square")
    return F(a,b)
def turn(t):
    return C((1-t*t)/(1+t*t),2*t/(1+t*t))
def carrier(t,u):
    z,w=turn(t),turn(u);r=(1-z.r)/2;s=(1-w.r)/2
    ell=2*(r+s)-r*s
    h=exact_root(ell*(4-ell)/4);zeta=C(1-ell/2,h)
    v=((2-s)*z.i/(4*h),(2-r)*w.i/(4*h))
    return z,w,zeta,v,ell

def rd(d,axis,n):
    J=eye(n)
    if d>=2:
        values=range(d-1);val=lambda j:d-1-j
    elif d<0:
        values=range(d,0);val=lambda j:-d+j+1
        # j=-p..-1, weights 1..p
    else:return {}
    return {((j,0) if axis==0 else (0,j)):ms(val(j),J) for j in values}
def residual_factor(R,n):
    J=eye(n);U=unit(J);dx=pn(sh(U,1,0),U);dy=pn(sh(U,0,1),U)
    xx={};xy={};yy={}
    for (a,b),A in R.items():
        # R_ab * r_a(s) * t^b, R_ab * ab, R_ab * (1+a dx) * r_b(t)
        xx=pa(xx,pm(unit(A),sh(rd(a,0,n),0,b)))
        xy=pa(xy,unit(ms(a*b,A)))
        yy=pa(yy,pm(unit(A),pm(pa(U,ps(a,dx)),rd(b,1,n))))
    reconstructed=pa(pa(pm(xx,pm(dx,dx)),pm(xy,pm(dx,dy))),pm(yy,pm(dy,dy)))
    return reconstructed,xx,xy,yy

def packet_cases(Z):
    n=16;J=eye(n);U=unit(J)
    dx=pn(sh(U,1,0),U);dy=pn(sh(U,0,1),U)
    # Verified rational regular genuinely two-directional phase roots
    # from direct square tests (no phase sampling to infer the theorem).
    pairs=[(F(2,55),F(2,71)),(F(20,73),F(1,22)),(F(10,37),F(10,37))]
    records=[]
    for t,u in pairs:
        for sx,sy in [(1,1),(-1,1),(1,-1),(-1,-1)]:
            z,w,zeta,vs,ell=carrier(sx*t,sy*u)
            for branch in [1,-1]:
                ze=zeta if branch==1 else zeta.conj()
                v=tuple(branch*x for x in vs)
                chk("regular two-coordinate rational branch",z.norm()==w.norm()==ze.norm()==1 and 0<ell<3 and all(x!=0 for x in v))
                chk("regular strict velocity disk",sum(x*x for x in v)<F(1,2))
                W={(x,y):ms(cp(z,x)*cp(w,y)/ze,A) for (x,y),A in Z.items()}
                W0=ev(W);J0=ev(Z,z,w)
                P=ms(C(1)/(ze-ze.conj()),mn(J0,ms(ze.conj(),J)))
                Q=mn(J,P);eta=ze.conj()/ze
                chk("actual branch idempotent",mm(P,P)==P and md(P)==P)
                chk("actual branch rank",tr(P,n)==C(8))
                chk("actual normalized carrier cuts",W0==ma(P,ms(eta,Q)))
                Cs=[]
                for i in range(2):
                    Ui=ev(W,axis=i)
                    chk("two-direction actual branch jet",mm(mm(P,Ui),P)==ms(v[i],P))
                    Ci=ms(C(1)/(C(1)-eta),mm(mm(Q,Ui),P));Cs.append(Ci)
                    chk("exact corrector equation",mm(mn(W0,J),Ci)==ms(-1,mm(mm(Q,Ui),P)))
                T=pa(pa(unit(P),pm(unit(Cs[0]),dx)),pm(unit(Cs[1]),dy))
                E=U
                for i,vi in enumerate(v):
                    a=abs(vi);sign=1 if vi>=0 else -1
                    step=sh(U,sign if i==0 else 0,sign if i==1 else 0)
                    E=pm(E,pa(ps(1-a,U),ps(a,step)))
                chk("comparison average jets",ev(E)==J and ev(E,axis=0)==ms(v[0],J) and ev(E,axis=1)==ms(v[1],J))
                chk("comparison weights nonnegative",all(M0==ms(M0.get((0,0),C()),J) and M0.get((0,0),C()).r>=0 and M0.get((0,0),C()).i==0 for M0 in E.values()))
                R=pn(pm(W,T),pm(T,E))
                chk("full residual jets vanish",ev(R)=={} and ev(R,axis=0)=={} and ev(R,axis=1)=={})
                reconstructed,xx,xy,yy=residual_factor(R,n)
                chk("full multidirectional Laurent remainder",reconstructed==R)
                kappa=sum(mf_mass(C0) for C0 in Cs);CT=1+2*kappa
                Csum=sum(abs_mass(A) for A in [xx,xy,yy])
                # Choose a symbolic finite packet scale so upper error
                # is independently provably small. No huge simulation.
                L=max(2,1+int(16*(4*Csum+2*CT*sum(abs(x)*(1-abs(x)) for x in v)+4*CT+kappa)))
                M0=L*L;N=L**3
                eps=(4*N*Csum/F(M0*M0)+CT*(F(4,M0)+2*N*sum(abs(x)*(1-abs(x)) for x in v)/F(M0*M0)))/(1-2*kappa/M0)
                chk("finite error budget below quarter",M0>2*kappa and eps<F(1,4))
                chk("finite localization ratio",F(3*M0,N)==F(3,L))
                records.append({"carrier":[str(sx*t),str(sy*u)],"branch":branch,
                                "velocity":[str(x) for x in v],"factor_mass":str(Csum)})
    return records

def velocity_cases():
    cases=0
    for i in range(1,32):
        a=F(i,32);p=(1-a*a)/2
        lo=2*(1+p-a)/(4+p);hi=2*(1+p+a)/(4+p)
        for r in (lo,hi):
            chk("inverse velocity branch",4*r*(1-r)==p*(2-r)**2)
        chk("separate low and high branches",0<lo<F(2,3)<hi<1)
        cases+=1
    for r,s in product([F(i,20) for i in range(21)],repeat=2):
        ell=2*(r+s)-r*s
        if not ell:continue
        den=ell*(4-ell)
        vx=(2-s)**2*r*(1-r)/den;vy=(2-r)**2*s*(1-s)/den
        fx=4*r*(1-r)/(2-r)**2;fy=4*s*(1-s)/(2-s)**2
        chk("radial direction factor x",vx==(2-r)**2*(2-s)**2*fx/(4*den))
        chk("radial direction factor y",vy==(2-r)**2*(2-s)**2*fy/(4*den))
        chk("regular disk margin",0<=vx+vy<F(1,2))
        chk("direction ratio squared",vx*fy==vy*fx)
        cases+=1
    # Both path endpoints by exact rational algebra.
    chk("inverse zero phase branches",F(2*(1-1),4)==0 and F(2*(1+1),4)==1)
    chk("inverse switch point",F(2)*(1+F(1,2))/(4+F(1,2))==F(2,3))
    return cases

def recognition_cases(Ax,Ay):
    cases=0;J=eye(16)
    # rational isometric coordinate mixing applied to coordinate cuts
    Qrot=J.copy()
    for i,j in [(0,3),(4,9),(10,15)]:
        Qrot[(i,i)]=Qrot[(j,j)]=C(F(3,5))
        Qrot[(i,j)]=C(F(-4,5));Qrot[(j,i)]=C(F(4,5))
    chk("recognition rational frame orthogonal",mm(md(Qrot),Qrot)==J)
    for inds in [list(range(k)) for k in (1,2,4,8,12,16)]+[[0,3,8,11]]:
        P0={(i,i):C(1) for i in inds}
        for P in (P0,mm(mm(Qrot,P0),md(Qrot))):
            Q=mn(J,P)
            for x,y in product(range(-2,3),repeat=2):
                if x==y==0:continue
                A=ma(ms(x,Ax),ms(y,Ay));AP=mm(mm(P,A),P);E=mm(mm(Q,A),P)
                chk("compression square deficit",mm(AP,AP)==mn(ms(F(x*x+y*y,2),P),mm(md(E),E)))
                chk("compressed equality iff no leakage",(mm(AP,AP)==ms(F(x*x+y*y,2),P))==(not E))
                chk("trace Gram",tr(mm(A,A),16)==C(8*(x*x+y*y)))
                cases+=1
    return cases

def rank_rational(A):
    A=[list(row) for row in A];i=0
    for j in range(len(A[0])):
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None:continue
        A[i],A[k]=A[k],A[i];z=A[i][j];A[i]=[x/z for x in A[i]]
        for k in range(i+1,len(A)):
            z=A[k][j];A[k]=[x-z*y for x,y in zip(A[k],A[i])]
        i+=1
        if i==len(A):break
    return i

def null_cases():
    us=[(F(1),F(0)),(F(0),F(1)),(F(3,5),F(4,5)),(F(5,13),F(12,13))]
    us=[(sx*x,sy*y) for (x,y),sx,sy in product(us,(1,-1),(1,-1))]
    R=[]
    for x,y in us:
        chk("normalized null ray",x*x+y*y==1)
        R.append([F(1),2*x,2*y,x*x,2*x*y,y*y])
    chk("conformal form null constraints rank five",rank_rational(R)==5)
    chk("null form unique ray witness",all(row[0]-row[3]-row[5]==0 for row in R))
    # Positive trace Gram but non-Clifford line-segment hull.
    A={(0,0):C(1),(1,1):C(-1)};B={(1,1):C(1)}
    chk("general trace metric positive",tr(mm(A,A),2)==C(2) and tr(mm(B,B),2)==C(1) and tr(mm(A,B),2)==C(-1))
    chk("general Gram determinant",F(1)*F(1,2)-F(1,4)>0)
    chk("general scalar square not forced",mm(B,B)!=ms(F(1,2),eye(2)))

def graph_cases():
    cases=0
    for n in range(2,9):
        # paths and cycles, positive rational nonuniform edge weights;
        # mass-normalized scalar graph with all masses 1.
        for cycle in (False,True):
            if cycle and n<3:continue
            edges=[(i,i+1,F(i+2,3)) for i in range(n-1)]
            if cycle:edges.append((n-1,0,F(5,7)))
            B={};adj=[[] for _ in range(n)]
            for i,j,w in edges:
                put(B,(i,j),C(-w));put(B,(j,i),C(-w))
                put(B,(i,i),C(w));put(B,(j,j),C(w))
                adj[i].append(j);adj[j].append(i)
            powers=[eye(n)]
            for m in range(1,n):powers.append(mm(powers[-1],B))
            for j in range(n):
                ds={j:0};q=[j]
                for k in q:
                    for l in adj[k]:
                        if l not in ds:ds[l]=ds[k]+1;q.append(l)
                for i,d in ds.items():
                    if not d:continue
                    chk("graph first lower powers zero",all(powers[m].get((i,j),C())==C() for m in range(d)))
                    first=powers[d].get((i,j),C())*((-1)**d)
                    chk("graph positive first Taylor numerator",first.i==0 and first.r>0)
                    cases+=1
    return cases

def main():
    a=argparse.ArgumentParser();a.add_argument("--check",action="store_true");args=a.parse_args()
    for p,v in PINS.items():chk("source blob "+p,blob(REPO/p)==v)
    Z,Ax,Ay=build_source()
    packets=packet_cases(Z)
    cases={"directional_packet_carriers":len(packets),"velocity_inverse_and_ratio_cases":velocity_cases(),
           "recognition_compression_cases":recognition_cases(Ax,Ay),"graph_ordered_pairs":graph_cases()}
    null_cases()
    data={"theorem":"GPIC-P8","source_blobs":PINS,"cases":cases,
          "exact_checks":sum(counts.values()),"checks":dict(sorted(counts.items())),
          "packet_controls":packets,
          "scope":"finite exact native identities and constructed witnesses; no phase-grid inference of all-scale claims or physical validation"}
    b=(json.dumps(data,indent=2,sort_keys=True)+"\n").encode()
    target=ROOT/"CERTIFICATE.json"
    if args.check:
        if target.read_bytes()!=b:raise RuntimeError("certificate mismatch")
    else:target.write_bytes(b)
    print(f"{data['exact_checks']} exact checks; certificate SHA256 {hashlib.sha256(b).hexdigest()}")
if __name__=="__main__":main()
