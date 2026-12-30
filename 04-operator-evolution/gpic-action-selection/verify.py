#!/usr/bin/env python3
"""Exact finite GPIC-P5 controls; general action-selection proofs are written."""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as R
from pathlib import Path

HERE=Path(__file__).resolve().parent
P2=HERE.parent/"gpic-phase"/"verify.py"
spec=importlib.util.spec_from_file_location("gpic_p2_exact",P2)
p2=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=p2
spec.loader.exec_module(p2)
C,eye,dag,mm,add,sub,scale,hs=p2.C,p2.eye,p2.dag,p2.mm,p2.add,p2.sub,p2.scale,p2.hs
I=C(0,1)
def zeros(n):return [[C() for _ in range(n)] for _ in range(n)]
def diag(values):return [[C(values[i]) if i==j else C() for j in range(len(values))] for i in range(len(values))]
def mat(rows):return [[x if isinstance(x,C) else C(x) for x in row] for row in rows]
def tr(a):return sum((a[i][i] for i in range(len(a))),C())
def powmat(a,k):
    b=eye(len(a))
    for _ in range(k):b=mm(a,b)
    return b
def comm(a,b):return sub(mm(a,b),mm(b,a))
def sum_mats(parts):
    v=zeros(len(parts[0]))
    for x in parts:v=add(v,x)
    return v
def blockdiag(a,b):
    n,m=len(a),len(b)
    return [[a[i][j] if i<n and j<n else b[i-n][j-n] if i>=n and j>=n else C()
             for j in range(n+m)] for i in range(n+m)]
def F(a,x,y):
    n=len(a);t=tr(a)
    return (tr(mm(a,a))*x+t*t*((y-x)/n)).r
def grad(a,x,y):
    return add(scale(2*x,a),scale(tr(a)*(2*(y-x)/len(a)),eye(len(a))))
def mean(xs,w):
    return scale(C(1)/sum(w),sum_mats([scale(a,x) for a,x in zip(w,xs)]))
def blob(p):
    data=p.read_bytes()
    return hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
def decode_potential(d1,d2,g1,g2):
    if not (0<d1<8 and 0<d2<8) or d1==d2:raise ValueError("invalid chords")
    rho=(d2*g1-d1*g2)/(d2-d1)
    if rho<=0:raise ValueError("nonpositive edge")
    eta=(g2-g1)/(2*rho*(d2-d1))
    if eta<0:raise ValueError("outside nonnegative model")
    return rho,eta
def decode_kinetic(a0,aw,omega):
    if not a0 or not aw or not omega:raise ValueError("degenerate torque or rate")
    alpha=(a0/aw-1)/(3*omega*omega)
    if alpha<0:raise ValueError("outside nonnegative model")
    return alpha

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
    A=mat([[2,C(R(1,3),R(2,5))],[C(R(1,3),R(-2,5)),-1]])
    B=mat([[R(-3,7),C(-1,R(1,2))],[C(-1,R(-1,2)),R(5,4)]])
    Cc=mat([[R(2,9),C(R(1,4),-1)],[C(R(1,4),1),R(5,8)]])
    mats=[A,B,Cc,eye(2),zeros(2)]
    U=mat([[R(3,5),C(0,R(4,5))],[C(0,R(4,5)),R(3,5)]])
    ck(mm(dag(U),U),eye(2),"unitary basis change")
    ledger_cases=0
    for a,b in [(R(1),R(1)),(R(2),R(3)),(R(3,7),R(9,5))]:
        for X in mats:
            ck(F(mm(mm(U,X),dag(U)),a,b),F(X,a,b),"quadratic conjugation")
            ck(F(X,a,b)>=0,True,"positive cost")
            ck(F(scale(-1,X),a,b),F(X,a,b),"even cost")
            for Y in mats:
                ck(F(add(X,Y),a,b)+F(sub(X,Y),a,b),2*F(X,a,b)+2*F(Y,a,b),"parallelogram")
                ck(grad(add(X,Y),a,b),add(grad(X,a,b),grad(Y,a,b)),"gradient additivity")
                ck(sum_mats([grad(X,a,b),grad(Y,a,b),grad(scale(-1,add(X,Y)),a,b)]),zeros(2),"ternary stationarity")
                for weights in [(R(1),R(1),R(1)),(R(2,3),R(4,5),R(5,7))]:
                    xs=[X,Y,Cc];M=mean(xs,weights)
                    ck(sum_mats([scale(w,grad(sub(x,M),a,b)) for x,w in zip(xs,weights)]),zeros(2),"weighted stationarity")
                    for Z in [A,B]:
                        lhs=sum(w*F(sub(x,Z),a,b) for x,w in zip(xs,weights))
                        const=sum(w*F(sub(x,M),a,b) for x,w in zip(xs,weights))
                        ck(lhs,const+sum(weights)*F(sub(Z,M),a,b),"weighted exact ledger")
                        ledger_cases+=1
    # Trace vs traceless classification controls.
    ck(F(diag([1,-1]),R(2),R(3)),R(4),"traceless scale")
    ck(F(eye(2),R(2),R(3)),R(6),"scalar scale")
    # Squared Schatten-four: exact homogeneous binary residual identities.
    def tr4(x):return tr(powmat(x,4)).r
    binary_cases=0
    for X in mats:
        for Y in mats:
            for a,b in [(R(1),R(1)),(R(2,3),R(5,7)),(R(5),R(1))]:
                M=mean([X,Y],[a,b]);D=sub(X,Y)
                ck(tr4(sub(X,M)),(b/(a+b))**4*tr4(D),"binary fourth-norm radial value")
                ck(tr4(sub(Y,M)),(a/(a+b))**4*tr4(D),"binary fourth-norm radial value")
                # Squared-root homogeneity yields weighted binary effective coefficient.
                ck(a*(b/(a+b))**2+b*(a/(a+b))**2,a*b/(a+b),"binary coefficient")
                binary_cases+=1
    # F4 parallelogram fails: F4(E11 +/- E22)=sqrt(2), not 2.
    E1=diag([1,0]);E2=diag([0,1])
    ck(tr4(add(E1,E2)),R(2),"squared norm root radicand")
    ck(tr4(sub(E1,E2)),R(2),"squared norm root radicand")
    ck(tr4(E1),R(1),"rank one")
    ck(tr4(E2),R(1),"rank one")
    ck(4*2==16,False,"cleared parallelogram counterexample (2sqrt2 != 4)")
    J=[diag([1 if i==j else -1 for j in range(3)]) for i in range(3)]
    for j in J:ck(mm(j,j),eye(3),"actual rank-one-plus involution")
    M=mean(J,[R(1)]*3);ck(M,scale(R(-1,3),eye(3)),"triple mean")
    residuals=[sub(j,M) for j in J]
    for x in residuals:ck(tr4(x),R(32,9),"same radical denominator")
    cube_sum=sum_mats([powmat(x,3) for x in residuals])
    ck(cube_sum,scale(R(16,9),eye(3)),"nonzero ternary gradient numerator")
    ck(tr(cube_sum),C(R(16,3)),"actual trace-direction descent witness")
    # Alternative action and generator tests; direct matrix commutators.
    Rot=mat([[0,-1],[1,0]])
    def cut(cs):
        c,s=cs
        return mat([[c,s],[s,-c]])
    def sin_diff(cs,ct):return cs[1]*ct[0]-cs[0]*ct[1]
    def dist(cs,ct):return 4*(1-cs[0]*ct[0]-cs[1]*ct[1])
    def momentum(G,m,alpha):return scale(m,sub(G,scale(alpha,powmat(G,3))))
    def kinetic(G,m,alpha):return -m*tr(powmat(G,2)).r/2+m*alpha*tr4(G)/4
    def potential(D,k,eta):return k*(tr(powmat(D,2)).r+2*eta*tr4(D))
    def force(J,k,eta,i,j):
        D=sub(J[i],J[j])
        return scale(k,comm(J[i],add(D,scale(4*eta,powmat(D,3)))))
    def state(cs,omega,m,k,alpha,eta):
        n=len(m);J=[cut(x) for x in cs]
        G=[scale(w,Rot) for w in omega]
        P=[momentum(g,mi,alpha) for g,mi in zip(G,m)]
        Jdot=[mm(g,j) for g,j in zip(G,J)]
        Pdot=[zeros(2) for _ in m]
        for (i,j),w in k.items():
            D=sub(J[i],J[j])
            dij=dist(cs[i],cs[j])
            ck(tr(powmat(D,2)),C(dij),"cut chord")
            ck(powmat(D,2),scale(dij/2,eye(2)),"rank-one squared difference")
            ck(tr4(D),dij*dij/2,"quartic pair cost")
            ck(potential(D,w,eta),w*(dij+eta*dij*dij),"rank-one potential")
            fij=force(J,w,eta,i,j);fji=force(J,w,eta,j,i)
            ck(add(fij,fji),zeros(2),"reciprocal force")
            Pdot[i]=add(Pdot[i],fij);Pdot[j]=add(Pdot[j],fji)
        acc=[]
        for i in range(n):
            ck(mm(J[i],J[i]),eye(2),"cut constraint")
            ck(add(mm(P[i],J[i]),mm(J[i],P[i])),zeros(2),"odd polynomial momentum")
            ck(comm(G[i],P[i]),zeros(2),"commuting momentum")
            ck(add(mm(P[i],Jdot[i]),mm(Jdot[i],P[i])),zeros(2),"tangent compatibility")
            ck(add(mm(Pdot[i],J[i]),mm(J[i],Pdot[i])),zeros(2),"odd torque")
            w=omega[i];mi=m[i]
            p=hs(Rot,Pdot[i])/2
            ck(p.i,R(0),"real angular torque")
            acc.append(p.r/(mi*(1+3*alpha*w*w)))
            expected=R(0)
            for j in range(n):
                if i==j:continue
                weight=k.get(tuple(sorted((i,j))),R(0))
                expected-=2*weight*(1+2*eta*dist(cs[i],cs[j]))*sin_diff(cs[i],cs[j])
            ck(p.r,expected,"unrestricted torque equals independent sinusoidal formula")
            ck(Pdot[i],scale(mi*(1+3*alpha*w*w)*acc[i],Rot),"exact momentum derivative")
        ck(sum_mats(Pdot),zeros(2),"total momentum conservation")
        # Differentiate the exact autonomous energy along its vector field.
        vdot=R(0)
        for (i,j),w in k.items():
            D=sub(J[i],J[j]);Ddot=sub(Jdot[i],Jdot[j])
            vdot+=(2*w*hs(add(D,scale(4*eta,powmat(D,3))),Ddot)).r
        kedot=sum(2*mi*(1+3*alpha*w*w)*w*a for mi,w,a in zip(m,omega,acc))
        ck(kedot+vdot,R(0),"exact energy derivative")
        return acc
    # Independent polynomial directional derivatives on a complex Hermitian cut pair:
    # the fourth-degree central stencil is exact, not a numerical finite difference.
    def derivative_poly(fun,h):
        return (8*(fun(h)-fun(-h))-(fun(2*h)-fun(-2*h)))/(12*h)
    def rankone(u):
        norm=sum((z.norm() for z in u),R(0))
        return sub(scale(C(2)/norm,p2.outer(u,u)),eye(len(u)))
    ji=rankone([C(1),C(R(1,2),R(1,3)),C()])
    jj=rankone([C(1),C(),C(R(2,3),R(-1,4))])
    X=mat([[I,C(R(1,3),R(1,2)),C(R(-1,4))],
           [C(R(-1,3),R(1,2)),C(),C(R(1,7),R(-1,5))],
           [C(R(1,4)),C(R(-1,7),R(-1,5)),-I]])
    ck(X,scale(-1,dag(X)),"skew variation")
    dj=comm(X,ji)
    ck(dj,dag(dj),"Hermitian tangent variation")
    G=scale(R(1,2),sub(X,mm(mm(ji,X),ji)))
    dG=scale(R(1,3),G)
    for z in [R(0),R(1,3),R(5,7)]:
        k,m=R(7,5),R(3,2)
        D=sub(ji,jj)
        pforce=force([ji,jj],k,z,0,1)
        direct=derivative_poly(lambda x:potential(add(D,scale(x,dj)),k,z),R(1,5))
        ck(direct,(-2*hs(X,pforce)).r,"independent quartic potential variation")
        directk=derivative_poly(lambda x:kinetic(add(G,scale(x,dG)),m,z),R(1,7))
        ck(directk,hs(momentum(G,m,z),dG).r,"independent quartic momentum variation")
    cs0=(R(1),R(0));cs1=(R(3,5),R(4,5));cs2=(R(0),R(1));cs3=(R(-3,5),R(4,5))
    def opposite(cs):return cs[0],-cs[1]
    scenarios=[]
    rates=[R(0),R(-2,3),R(1,5),R(4,3)]
    for alpha in [R(0),R(1,3),R(5,7)]:
        # Scalar monotone momentum maps agree on free stationary generators.
        wvals=sorted(set(rates))
        pvals=[w+alpha*w**3 for w in wvals]
        ck(all(x<y for x,y in zip(pvals,pvals[1:])),True,"strict momentum injectivity control")
        for w in rates:
            ck(state([cs0],[w],[R(2)],{},alpha,R(0)),[R(0)],"same free stationary rate")
            g=scale(w,Rot);h=scale(R(2,3),Rot)
            ck(kinetic(blockdiag(g,h),R(2),alpha),kinetic(g,R(2),alpha)+kinetic(h,R(2),alpha),"direct-sum kinetic additivity")
        for eta in [R(0),R(1,8),R(3,5)]:
            for rho in [R(2,3),R(5,4)]:
                m=[R(3),R(4),R(2)]
                k={(0,1):rho*m[0],(0,2):R(7,9),(1,2):R(1,3)}
                # Other node deliberately held fixed, not zero.
                gs=[]
                for cs in [cs1,cs2]:
                    ap=state([cs0,cs,cs3],[R(0)]*3,m,k,alpha,eta)[0]
                    am=state([cs0,opposite(cs),cs3],[R(0)]*3,m,k,alpha,eta)[0]
                    g=(ap-am)/(4*cs[1]);d=dist(cs0,cs)
                    ck(g,rho*(1+2*eta*d),"rest potential probe")
                    gs.append((d,g))
                q,e=decode_potential(gs[0][0],gs[1][0],gs[0][1],gs[1][1])
                ck((q,e),(rho,eta),"two-chord inverse")
                a0=state([cs0,cs1,cs3],[R(0)]*3,m,k,alpha,eta)[0]
                for w in [R(2,3),R(-1,2)]:
                    aw=state([cs0,cs1,cs3],[w,R(1,7),R(0)],m,k,alpha,eta)[0]
                    ck(decode_kinetic(a0,aw,w),alpha,"nonzero rate inverse")
                D=sub(cut(cs0),cut(cs1));D2=sub(cut(cs0),cut(cs3))
                ck(potential(blockdiag(D,D2),R(2),eta),potential(D,R(2),eta)+potential(D2,R(2),eta),"direct-sum potential additivity")
                scenarios.append({"alpha":str(alpha),"eta":str(eta),"rho":str(rho),"g1":str(gs[0][1]),"g2":str(gs[1][1])})
    # General action can agree at two chords without being the selected quartic family.
    d1,d2=dist(cs0,cs1),dist(cs0,cs2)
    def alt_gp(d):return 1+R(1,9)*(d-d1)**2*(d-d2)**2
    ck(alt_gp(d1),R(1),"nonparametric two-point collision")
    ck(alt_gp(d2),R(1),"nonparametric two-point collision")
    ck(alt_gp(dist(cs0,cs3))>1,True,"third chord distinguishes")
    rejects(lambda:decode_potential(R(2),R(2),R(1),R(1)),"coincident distances")
    rejects(lambda:decode_potential(R(2),R(4),R(1),R(3)),"negative intercept")
    rejects(lambda:decode_potential(R(2),R(4),R(2),R(1)),"negative eta")
    rejects(lambda:decode_kinetic(R(0),R(0),R(1)),"zero torque")
    rejects(lambda:decode_kinetic(R(1),R(1),R(0)),"zero rate")
    rejects(lambda:decode_kinetic(R(1),R(2),R(1)),"negative alpha")
    return {"schema":"GPIC-P5-exact-v1","checks":checks,"weighted_ledger_cases":ledger_cases,
            "binary_schatten_cases":binary_cases,"ternary_schatten_cube_sum_diagonal":"16/9",
            "action_scenarios":scenarios,"scope":"finite exact controls of conditional action rigidity, not empirical law selection"}
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--rcd-source",type=Path,required=True)
    p.add_argument("--sgc-source",type=Path,required=True)
    p.add_argument("--rcg-source",type=Path,required=True)
    modes=p.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write",action="store_true")
    modes.add_argument("--check",action="store_true")
    args=p.parse_args()
    repo=HERE.parents[1]
    pins={
        "RCD":(args.rcd_source,"031de9a841b90dd643bc93e3e60a2ae066ea8f9d"),
        "SGC":(args.sgc_source,"39e7f174740b54b7125f54d96f5d98f18482fcd8"),
        "RCG":(args.rcg_source,"81c0568a6662c13cd957f0ccd3255ab525c93c0d"),
        "GPIC-P4":(repo/"02-relational-response/NATIVE_INTERACTION_SOURCE_INVERSE.md","f5c45ac8784fe7c7946534c0a4f8936b74c13f20"),
        "GPIC-P2-verifier":(P2,"589d2391112d3bf4b26548f77f70a32d8ee43ff2")}
    for name,(path,expected) in pins.items():
        if blob(path)!=expected:raise SystemExit("Source blob mismatch: "+name)
    report=verify();report["source_git_blobs"]={name:expected for name,(_,expected) in pins.items()}
    out=json.dumps(report,indent=2,sort_keys=True)+"\n"
    dest=HERE/"CERTIFICATE.json"
    if args.write:dest.write_text(out,encoding="utf-8")
    elif dest.read_text(encoding="utf-8")!=out:raise SystemExit("certificate mismatch")
    print(f"GPIC-P5 PASS: {report['checks']} exact checks; {len(report['action_scenarios'])} action scenarios; SHA256 {hashlib.sha256(out.encode()).hexdigest()}")
if __name__=="__main__": main()
