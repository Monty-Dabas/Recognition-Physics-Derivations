#!/usr/bin/env python3
"""Exact rational / Gaussian rational replay of GPIC-P7, not physical data."""
import argparse
import hashlib
import importlib.util
import json
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
PINS = {
    "sce": "a05e51787cbd7b13c12c9d826bb98e8fde40082a",
    "rcg": "81c0568a6662c13cd957f0ccd3255ab525c93c0d",
    "aeg": "ff32b4ed52bf9b29ab86c19ff091b7d08b285902",
}
LOCAL = {
    "02-relational-response/NATIVE_COMPLEMENTARY_RESPONSE_SELECTION.md": "b69c700b7f8b6226470f0dc3e562d19f95c4203b",
    "02-relational-response/NATIVE_SOURCE_SELECTED_PHASE_DYNAMICS.md": "65a603c5de7cb6df4812c50c2d0e6098099dffee",
    "02-relational-response/OBSERVER_METRIC_FOUNDATION_R12.md": "246fc0f9fd40e2c4af08eb61a00c0acd9b3c34ab",
    "04-operator-evolution/gpic-phase/verify.py": "589d2391112d3bf4b26548f77f70a32d8ee43ff2",
}
checks = {}
def check(label, condition):
    if not condition:
        raise RuntimeError("failed: " + label)
    checks[label] = checks.get(label,0)+1
def blob(path):
    data = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
def load_helpers():
    p=REPO/"04-operator-evolution/gpic-phase/verify.py"
    spec=importlib.util.spec_from_file_location("p7_exact_complex",p)
    m=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=m
    spec.loader.exec_module(m)
    return m
M=load_helpers()
C=M.C
I=M.I
mm,dag,eye,scale,add,sub=M.mm,M.dag,M.eye,M.scale,M.add,M.sub

def mat(rows):
    return [[M.as_c(x) for x in row] for row in rows]
def zero(n,m):
    return mat([[0]*m for _ in range(n)])
def col(A,j):
    return [[r[j]] for r in A]
def cols(A,js):
    return [[r[j] for j in js] for r in A]
def rows(A,js):
    return [A[j][:] for j in js]
def minor(A,js):
    return cols(rows(A,js),js)
def concat(A,B):
    return [x+y for x,y in zip(A,B)]
def tr(A):
    return sum((r[i] for i,r in enumerate(A)),C())
def rref(A):
    X=[r[:] for r in A]; n=len(X); m=len(X[0]); i=0; piv=[]
    for j in range(m):
        k=next((k for k in range(i,n) if X[k][j]!=C()),None)
        if k is None:
            continue
        X[i],X[k]=X[k],X[i]
        a=X[i][j]; X[i]=[u/a for u in X[i]]
        for k in range(n):
            if k!=i:
                a=X[k][j]; X[k]=[u-a*v for u,v in zip(X[k],X[i])]
        piv.append(j); i+=1
        if i==n:
            break
    return X,piv
def rank(A):
    return len(rref(A)[1])
def inv(A):
    n=len(A); X,piv=rref(concat(A,eye(n)))
    if piv!=list(range(n)):
        raise ValueError("singular matrix")
    return [r[n:] for r in X]
def det(A):
    X=[r[:] for r in A]; n=len(X); d=C(1)
    for i in range(n):
        k=next((k for k in range(i,n) if X[k][i]!=C()),None)
        if k is None:
            return C()
        if k!=i:
            X[i],X[k]=X[k],X[i]; d=-d
        p=X[i][i]; d=d*p
        for j in range(i+1,n):
            k=X[j][i]/p
            X[j]=[a-k*b for a,b in zip(X[j],X[i])]
    return d
def block(H,h=1):
    n=len(H)
    return [[C(h)]+[C()]*n]+[[C()]+r for r in H]
def zcut(n):
    return block(scale(-1,eye(n)))
def gen(a,b):
    return [[C()]+b]+[[r[0]]+[C()]*len(a) for r in a]
def cayley(G):
    return mm(add(eye(len(G)),G),inv(sub(eye(len(G)),G)))
def form_adjoint(H,X):
    return mm(mm(inv(H),dag(X)),H)
def psd(Q):
    # Exact all-principal-minor criterion; small control banks only.
    from itertools import combinations
    if Q!=dag(Q):
        return False
    for k in range(1,len(Q)+1):
        for js in combinations(range(len(Q)),k):
            x=det(minor(Q,js))
            if x.i or x.r<0:
                return False
    return True
def reconstruct(A,B):
    d=len(A); Q=scale(-1,mm(B,A))
    if rank(A)!=d or Q!=dag(Q):
        raise ValueError("joint source fails complete Hermitian admission")
    js=rref(A)[1]; S=cols(A,js); L=inv(S)
    Qb=minor(Q,js)
    # Leading positive principal pivots on ONE basis suffice, provided
    # every ordered reverse port agrees with the reconstructed form.
    if any(det(minor(Qb,list(range(k)))).r<=0 for k in range(1,d+1)):
        raise ValueError("joint source fails positive basis admission")
    H=mm(mm(dag(L),Qb),L)
    if mm(dag(A),H)!=scale(-1,B):
        raise ValueError("reverse relation failure")
    return Q,H
def reject(A,B):
    try:
        reconstruct(A,B)
    except ValueError:
        return True
    return False

def full_cases():
    count=0
    # Known construction for independent expected metric, then recover
    # exclusively from A,B. Both real and genuinely complex cases.
    for dim in (1,2,3):
        for j in range(1,13):
            for complex_case in (False,True):
                L=mat([[F(2+i+j%3,2) if i==k else
                          C(F(i+k+j,7),F(j-i,9) if complex_case else 0) if k>i else 0
                          for k in range(dim)] for i in range(dim)])
                H0=mm(dag(L),L)
                U=mat([[1 if i==k else (C(F(j+k,11),F(i+1,7) if complex_case else 0) if k>i else 0)
                         for k in range(dim)] for i in range(dim)])
                extras=mat([[C(F(i+j+1,6),F(j-i,8) if complex_case else 0),
                             C(F(2*i-j,9),F(i+j,5) if complex_case else 0)] for i in range(dim)])
                A=concat(U,extras)
                B=scale(-1,mm(dag(A),H0))
                # Use non-prefix basis to verify basis independence.
                Q,H=reconstruct(A,B)
                check("source Gram recovered",Q==mm(mm(dag(A),H0),A))
                check("metric reconstruction",H==H0)
                check("positive admission",psd(H) and rank(H)==dim)
                check("all reverse ports",mm(dag(A),H)==scale(-1,B))
                check("Gram relation and rank",rank(Q)==rank(A))
                # Coordinate change on W, including shear/complex entries.
                S=mat([[2 if i==k else (C(F(i+j,5),F(k,4) if complex_case else 0) if k>i else 0)
                         for k in range(dim)] for i in range(dim)])
                Si=inv(S); At=mm(S,A); Bt=mm(B,Si)
                Qt,Ht=reconstruct(At,Bt)
                check("return coordinate invariance",Qt==Q)
                check("metric coordinate congruence",Ht==mm(mm(dag(Si),H),Si))
                marker=C(F(2,3),F(j,7) if complex_case else 0)
                Ac=scale(marker,A); Bc=scale(C(1)/marker,B)
                Qc,Hc=reconstruct(Ac,Bc)
                check("anchor rescale return",Qc==Q)
                check("anchor rescale normalized metric",Hc==scale(C(1)/C(marker.norm()),H))
                # direct ordered operator multiplication and actual rational cut
                Z=zcut(dim); E=block(H); Pp=scale(C(F(1,2)),add(eye(dim+1),Z))
                G=[gen(col(A,k),B[k]) for k in range(len(B))]
                for i,g in enumerate(G):
                    check("raw signed oddness",mm(mm(Z,g),Z)==scale(-1,g))
                    check("recovered skew-adjoint",add(mm(E,g),mm(dag(g),E))==zero(dim+1,dim+1))
                    V=mm(g,Z)
                    check("recovered self-adjoint tangent",mm(E,V)==mm(dag(V),E))
                    # keep rational short branch; Cayley(g/2) Z
                    K=mm(cayley(scale(C(F(1,2)),g)),Z)
                    check("short cut involution",mm(K,K)==eye(dim+1))
                    check("short cut self-adjoint",mm(E,K)==mm(dag(K),E))
                    for k,t in enumerate(G):
                        check("ordered returned trace",Q[i][k]==-tr(mm(mm(Pp,g),t)))
                        # squared normalized phase; direct source inner product
                        if Q[i][i]!=C() and Q[k][k]!=C():
                            val=mm(mm(dag(col(A,i)),H),col(A,k))[0][0]
                            check("phase squared overlap",
                                  C(val.norm())/(Q[i][i]*Q[k][k])==
                                  Q[i][k]*Q[k][i]/(Q[i][i]*Q[k][k]))
                # Verify equivalence intertwines all raw matrices, not only Q.
                Sfull=block(S)
                for k,g in enumerate(G):
                    gt=gen(col(At,k),Bt[k])
                    check("source isomorphism",mm(Sfull,g)==mm(gt,Sfull))
                # Recover using an alternate basis: last two extras when feasible.
                from itertools import combinations
                for js in combinations(range(len(B)),dim):
                    s=cols(A,js)
                    if rank(s)==dim:
                        l=inv(s)
                        check("independent bank equality",mm(mm(dag(l),minor(Q,js)),l)==H)
                count+=1
    return count

def incomplete_cases():
    count=0
    for d,r,j in product((2,3,4),(1,2,3),range(1,6)):
        if r>=d:
            continue
        X=mat([[1 if i==k else F(i+j,4) if k>i else 0 for k in range(d)] for i in range(d)])
        U=cols(X,list(range(r))); N=cols(X,list(range(r,d)))
        A=concat(U,scale(2,U))
        L=inv(X)
        for t in (F(1,2),F(2),F(7,3)):
            D=mat([[1+i if i==k and i<r else t*(1+i) if i==k else 0 for k in range(d)] for i in range(d)])
            HH=mm(mm(dag(L),D),L)
            B=scale(-1,mm(dag(A),HH))
            Q=scale(-1,mm(B,A))
            check("incomplete positive return",psd(Q) and rank(Q)==r==rank(A))
            check("invisible complement",mm(B,N)==zero(2*r,d-r))
            check("recovered orthogonal split",mm(mm(dag(U),HH),N)==zero(r,d-r))
            check("rank complete combined bases",rank(concat(U,N))==d)
            check("common reverse-port relations",rows(B,list(range(r,2*r)))==scale(2,rows(B,list(range(r)))))
            if t==F(1,2):
                baseline=(B,Q,HH)
            else:
                check("unseen metric deformation same data",(B,Q)==baseline[:2])
                check("unseen metric not determined",HH!=baseline[2])
                check("recognized metric fixed",mm(mm(dag(U),HH),U)==mm(mm(dag(U),baseline[2]),U))
            count+=1
    # Joint negativity despite all pairwise strictly positive.
    Q=mat([[1 if i==j else F(-3,4) for j in range(3)] for i in range(3)])
    check("pairwise admission but global rejection",all(psd(minor(Q,[i,j])) for i,j in [(0,1),(0,2),(1,2)]) and not psd(Q))
    check("global negative source",reject(eye(3),scale(-1,Q)))
    check("global negative eigenvector",mm(Q,mat([[1],[1],[1]]))==mat([[F(-1,2)]]*3))
    Q=mat([[1,F(1,2)],[0,1]])
    check("nonreciprocal joint rejection",reject(eye(2),scale(-1,Q)))
    A=mat([[1,1],[0,0]]); B=mat([[-1,0],[-1,1]])
    Q=scale(-1,mm(B,A))
    check("positive restricted bank",psd(Q) and rank(Q)==rank(A)==1)
    c=mat([[1],[-1]])
    check("reverse relation rejection",mm(A,c)==zero(2,1) and mm(dag(c),B)!=zero(1,2))
    A=eye(2); B1=scale(-1,eye(2)); B2=mat([[-1,F(-1,2)],[F(-1,2),-1]])
    Q1,H1=reconstruct(A,B1); Q2,H2=reconstruct(A,B2)
    check("single returns blind",all(Q1[i][i]==Q2[i][i] for i in range(2)) and H1!=H2)
    return count

def solve_linear(columns,y):
    # Columns and y are exact vector columns, possibly overdetermined.
    X=[[c[i][0] for c in columns]+[y[i][0]] for i in range(len(y))]
    R,piv=rref(X); n=len(columns)
    if piv!=list(range(n)):
        raise ValueError("not uniquely consistent")
    return [R[i][-1] for i in range(n)]
def flatten(A):
    return [[a] for r in A for a in r]
def least(A,dA,H,dH,weights,complex_case=False):
    # Exact independent solve on H-skew generators (HK skew).
    n=len(H); Hi=inv(H)
    G0=scale(C(F(1,2)),mm(Hi,dH))
    rr=add(dA,mm(G0,A))
    W=mat([[weights[i] if i==j else 0 for j in range(len(weights))] for i in range(len(weights))])
    S=mm(mm(mm(A,W),dag(A)),H)
    T=mm(mm(mm(rr,W),dag(A)),H)
    right=sub(form_adjoint(H,T),T)
    basis=[]
    for i in range(n):
        if complex_case:
            J=zero(n,n); J[i][i]=I
            basis.append(mm(Hi,J))
        for j in range(i+1,n):
            J=zero(n,n); J[i][j]=C(1); J[j][i]=C(-1)
            basis.append(mm(Hi,J))
            if complex_case:
                J=zero(n,n); J[i][j]=I; J[j][i]=I
                basis.append(mm(Hi,J))
    if basis:
        cs=solve_linear([flatten(add(mm(K,S),mm(S,K))) for K in basis],flatten(right))
        check("real skew basis coefficients",all(q.i==0 for q in cs))
    else:
        cs=[]
    K=zero(n,n)
    for c,b in zip(cs,basis):
        K=add(K,scale(c,b))
    G=add(G0,K)
    check("least connection metric compatibility",add(mm(dag(G),H),mm(H,G))==dH)
    check("least normal equation",add(mm(K,S),mm(S,K))==right)
    check("least skew solution",form_adjoint(H,K)==scale(-1,K))
    def obj(X):
        R=add(dA,mm(X,A))
        return tr(mm(mm(mm(H,R),W),dag(R))).r
    for L in basis:
        check("strict objective perturbation",obj(add(G,L))>obj(G) and obj(sub(G,L))>obj(G))
    return G

def dynamic_cases():
    count=0
    for t in [F(i,3) for i in range(-4,5)]:
        for j in range(1,6):
            # H_t is independently formed from L_t, then discarded in reconstruction.
            L=mat([[1,t],[0,2+j]]); dL=mat([[0,1],[0,0]])
            H0=mm(dag(L),L); H1=add(mm(dag(dL),L),mm(dag(L),dL))
            A=mat([[1,t,j],[0,1,t+j]])
            dA=mat([[0,1,0],[0,0,1]])
            B=scale(-1,mm(dag(A),H0))
            dB=scale(-1,add(mm(dag(dA),H0),mm(dag(A),H1)))
            Q,H=reconstruct(A,B)
            dQ=scale(-1,add(mm(dB,A),mm(B,dA)))
            js=[0,1]; S=cols(A,js); Si=inv(S)
            C0=mm(Si,cols(dA,js)); Q0=minor(Q,js)
            D=mm(mm(dag(Si),sub(sub(minor(dQ,js),mm(dag(C0),Q0)),mm(Q0,C0))),Si)
            check("source differentiated metric",D==H1)
            check("differentiated reverse port",add(mm(dag(dA),H),mm(dag(A),D))==scale(-1,dB))
            G=least(A,dA,H,D,[1,2,3])
            # moving coordinates: a_tilde=Sx a, H_tilde=Sx^-dag H Sx^-1.
            X=mat([[2,t+j],[0,1]]); dX=mat([[0,1],[0,0]]); Xi=inv(X)
            dXi=scale(-1,mm(mm(Xi,dX),Xi))
            At=mm(X,A); dAt=add(mm(dX,A),mm(X,dA))
            Bt=mm(B,Xi); Qt,Ht=reconstruct(At,Bt)
            dHt=add(add(mm(mm(dag(dXi),H),Xi),mm(mm(dag(Xi),D),Xi)),mm(mm(dag(Xi),H),dXi))
            Gt=least(At,dAt,Ht,dHt,[1,2,3])
            check("metric connection covariance",Gt==sub(mm(mm(X,G),Xi),mm(dX,Xi)))
            # Parallel transported constant-Q source, separately.
            Aold=mat([[1,0,j],[0,1,2]])
            Bold=scale(-1,dag(Aold))
            Ap=mm(X,Aold); Bp=mm(Bold,Xi)
            Qp,Hp=reconstruct(Ap,Bp)
            dAp=mm(dX,Aold)
            dHp=add(mm(dag(dXi),Xi),mm(dag(Xi),dXi))
            Gp=least(Ap,dAp,Hp,dHp,[1,2,3])
            check("constant source return",Qp==scale(-1,mm(Bold,Aold)))
            check("least connection parallel reduction",add(dAp,mm(Gp,Ap))==zero(2,3))
            check("constant source transport formula",Gp==scale(-1,mm(dX,Xi)))
            count+=1
    return count

def complex_connection_cases():
    count=0
    for t,j in product([F(-1),F(0),F(1,2),F(2)],range(1,5)):
        L=mat([[1,C(t,F(j,3))],[0,2]])
        dL=mat([[0,C(1,F(1,3))],[0,0]])
        H0=mm(dag(L),L)
        dH0=add(mm(dag(dL),L),mm(dag(L),dL))
        A=mat([[1,C(t,F(j,4)),C(1,t)],[0,1,C(t,F(2,3))]])
        dA=mat([[0,1,I],[0,0,1]])
        B=scale(-1,mm(dag(A),H0))
        dB=scale(-1,add(mm(dag(dA),H0),mm(dag(A),dH0)))
        Q,H=reconstruct(A,B)
        dQ=scale(-1,add(mm(dB,A),mm(B,dA)))
        js=[0,1]; S=cols(A,js); Si=inv(S); C0=mm(Si,cols(dA,js))
        Q0=minor(Q,js)
        D=mm(mm(dag(Si),sub(sub(minor(dQ,js),mm(dag(C0),Q0)),mm(Q0,C0))),Si)
        check("complex source metric derivative",D==dH0)
        G=least(A,dA,H,D,[1,2,3],complex_case=True)
        # Complex moving frame as well as complex source marks.
        X=mat([[1,C(t,F(j,5))],[0,C(1,F(1,2))]])
        dX=mat([[0,1],[0,0]]); Xi=inv(X); dXi=scale(-1,mm(mm(Xi,dX),Xi))
        At=mm(X,A); dAt=add(mm(dX,A),mm(X,dA))
        _,Ht=reconstruct(At,mm(B,Xi))
        dHt=add(add(mm(mm(dag(dXi),H),Xi),mm(mm(dag(Xi),D),Xi)),mm(mm(dag(Xi),H),dXi))
        Gt=least(At,dAt,Ht,dHt,[1,2,3],complex_case=True)
        check("complex connection covariance",Gt==sub(mm(mm(X,G),Xi),mm(dX,Xi)))
        count+=1
    return count

def curvature_cases():
    count=0
    R=mat([[0,-1],[1,0]])
    for x,y,c in product((F(-2),F(-1,3),F(0),F(2,5),F(1)),repeat=3):
        if c<=0:
            continue
        A=mat([[1,0,x],[0,1,y]])
        B=scale(-1,dag(A))
        Q,H=reconstruct(A,B)
        check("curvature source metric recovered",H==eye(2))
        dAx=mat([[0,0,1],[0,0,0]])
        dAy=mat([[0,0,0],[0,0,1]])
        Gx=least(A,dAx,H,zero(2,2),[c/2,c/2,1])
        Gy=least(A,dAy,H,zero(2,2),[c/2,c/2,1])
        den=c+x*x+y*y
        check("curvature coefficient x",Gx==scale(C(y/den),R))
        check("curvature coefficient y",Gy==scale(C(-x/den),R))
        # Differentiate the scalar normal equations D*omega_y=-x and
        # D*omega_x=y independently at each rational point.
        dxwy=(-1-2*x*Gy[1][0].r)/den
        dywx=(1-2*y*Gx[1][0].r)/den
        Fxy=add(scale(C(dxwy-dywx),R),sub(mm(Gx,Gy),mm(Gy,Gx)))
        check("exact recognition curvature",Fxy==scale(C(-2*c/(den*den)),R))
        check("nonzero curvature flat metric",Fxy!=zero(2,2) and H==eye(2))
        count+=1
    return count

def main():
    parser=argparse.ArgumentParser()
    for key in PINS:
        parser.add_argument("--"+key+"-source",type=Path,required=True)
    parser.add_argument("--check",action="store_true")
    args=parser.parse_args()
    for key,v in PINS.items():
        check("source blob "+key,blob(getattr(args,key+"_source"))==v)
    for path,v in LOCAL.items():
        check("local antecedent "+path,blob(REPO/path)==v)
    cases={"complete_complex_and_real":full_cases(),"incomplete_metric_extensions":incomplete_cases(),
           "dynamic_metric_connection":dynamic_cases(),"complex_metric_connection":complex_connection_cases(),"curvature_parameter_points":curvature_cases()}
    result={"theorem":"GPIC-P7","source_blobs":PINS,"local_blobs":LOCAL,"cases":cases,
            "exact_checks":sum(checks.values()),"checks":dict(sorted(checks.items())),
            "scope":"finite exact algebraic witnesses; no empirical metric or spacetime validation"}
    data=(json.dumps(result,indent=2,sort_keys=True)+"\n").encode()
    p=ROOT/"CERTIFICATE.json"
    if args.check:
        if p.read_bytes()!=data:
            raise RuntimeError("certificate mismatch")
    else:
        p.write_bytes(data)
    print(f"{result['exact_checks']} exact checks; certificate SHA256 {hashlib.sha256(data).hexdigest()}")
if __name__=="__main__":
    main()
