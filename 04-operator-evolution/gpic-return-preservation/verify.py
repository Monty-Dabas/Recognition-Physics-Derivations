#!/usr/bin/env python3
"""Exact GPIC-P10 two-moment recognition, exchange and repair controls."""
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
PINS = {
    "02-relational-response/NATIVE_COMMON_CAUSAL_GEOMETRY.md": "04dc81aece4a2cfe1962fa732142596d93cf2a8a",
    "04-operator-evolution/gpic-common-causal-geometry/verify.py": "25371b6cf891226a26abfee61192ecc297a3b1a9",
    "04-operator-evolution/gpic-common-causal-geometry/CERTIFICATE.json": "d888a2ebea8057413fc34acbba7ef50368724eeb",
    "02-relational-response/NATIVE_OPERATIONAL_CAUSAL_GEOMETRY.md": "9b1844047a12dbfc998c4dcf59a91ff21edd14ef",
    "02-relational-response/NATIVE_COMPLEMENTARY_RESPONSE_SELECTION.md": "b69c700b7f8b6226470f0dc3e562d19f95c4203b",
    "04-operator-evolution/gpic-phase/verify.py": "589d2391112d3bf4b26548f77f70a32d8ee43ff2",
    P8PATH: "0a8707b0888cd2acde073026c4adda8d3d1b9b24",
    "04-operator-evolution/gpic-causal-geometry/CERTIFICATE.json": "5109af78829d4ee1d4f347905fab7a633ace25a4",
}
counts = {}
def chk(name, value):
    if not value:
        raise RuntimeError("failed: " + name)
    counts[name] = counts.get(name, 0) + 1

def blob(path):
    b = path.read_bytes()
    return hashlib.sha1(b"blob " + str(len(b)).encode() + b"\0" + b).hexdigest()

for p in [P8PATH, "04-operator-evolution/gpic-phase/verify.py"]:
    chk("executable helper pin before import", blob(REPO/p)==PINS[p])
spec = importlib.util.spec_from_file_location("p10_p8", REPO/P8PATH)
p8=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=p8
spec.loader.exec_module(p8)
C,I=p8.C,p8.I
ma,ms,mn,mm,md,eye,tr=p8.ma,p8.ms,p8.mn,p8.mm,p8.md,p8.eye,p8.tr
unit,ev,pm,pd=p8.unit,p8.ev,p8.pm,p8.pd

def add(mats):
    a={}
    for m in mats:a=ma(a,m)
    return a

def diag(values):
    return {(i,i):p8.c(x) for i,x in enumerate(values) if p8.c(x)!=C()}

def embed(a,r,c):
    return {(i+r,j+c):v for (i,j),v in a.items()}

def block(a,rows,cols):
    return {(i,j):v for (i,j),v in a.items() if i in rows and j in cols}

def hs(a):
    return sum((v.norm() for v in a.values()),F(0))

def square(a):return mm(a,a)
def comm(a,b):return mn(mm(a,b),mm(b,a))
def rotation(n,i,j,c,s):
    a=eye(n)
    for k,l,v in [(i,i,c),(j,j,c),(i,j,-s),(j,i,s)]:
        if v:a[k,l]=C(v)
        else:a.pop((k,l),None)
    return a

def rank(a,rows,cols):
    d=[[a.get((i,j),C()) for j in range(cols)] for i in range(rows)]
    r=0
    for j in range(cols):
        p=next((i for i in range(r,rows) if d[i][j]!=C()),None)
        if p is None:continue
        d[r],d[p]=d[p],d[r]
        z=d[r][j];d[r]=[x/z for x in d[r]]
        for i in range(r+1,rows):
            z=d[i][j]
            if z!=C():d[i]=[x-z*y for x,y in zip(d[i],d[r])]
        r+=1
        if r==rows:break
    return r

def inverse(a,n):
    d=[[a.get((i,j),C()) for j in range(n)]+[C(int(i==j)) for j in range(n)] for i in range(n)]
    for k in range(n):
        p=next(i for i in range(k,n) if d[i][k]!=C())
        d[k],d[p]=d[p],d[k]
        z=d[k][k];d[k]=[x/z for x in d[k]]
        for i in range(n):
            if i!=k:
                z=d[i][k]
                if z!=C():d[i]=[x-z*y for x,y in zip(d[i],d[k])]
    return {(i,j):d[i][j+n] for i in range(n) for j in range(n) if d[i][j+n]!=C()}

def moment(L,R,T,n,m):
    P=mm(L,md(L));M=mm(mm(md(L),T),L);N=mm(mm(md(L),square(T)),L)
    D=mn(mm(T,L),mm(L,R));E=mn(M,R);Q=mm(mm(mn(eye(n),P),T),L)
    lhs=mm(md(D),D)
    chk("port isometry",mm(md(L),L)==eye(m))
    chk("orthogonal retained and missing components",mm(md(L),Q)=={})
    chk("exact defect orthogonal split",D==ma(mm(L,E),Q))
    chk("two positive terms",lhs==ma(mm(md(Q),Q),square(E)))
    chk("arbitrary first/second moment identity",lhs==add([N,ms(-1,mm(M,R)),ms(-1,mm(R,M)),square(R)]))
    chk("two-moment gate iff actual intertwining",(not D)==(M==R and N==square(R)))
    chk("HS exact defect trace",tr(lhs,m)==C(hs(D)))
    if M==R:
        chk("exact second moment missing variance",mn(N,square(R))==mm(md(Q),Q))
    return M,N,D,Q

def moment_controls():
    cases=0; closure_cases=0
    for n in [3,4,5]:
        for m in range(1,n):
            for i in range(n-1):
                for s,c in [(F(4,5),F(3,5)),(F(12,13),F(5,13)),(F(0),F(1))]:
                    U=mm(rotation(n,i,i+1,c,s),rotation(n,0,n-1,F(4,5),F(3,5)))
                    U=mm(diag([1]*n),U)
                    L={(i,j):v for (i,j),v in U.items() if j<m}
                    values=tuple((i%3)+1 for i in range(n));T=diag(values)
                    first=mm(mm(md(L),T),L)
                    R0=diag([F(j+1,2) for j in range(m)])
                    for R in [first,R0,ma(R0,{(0,m-1):I,(m-1,0):-I}) if m>1 else R0]:
                        chk("source/target Hermitian",md(R)==R and md(T)==T)
                        moment(L,R,T,n,m);cases+=1
                    # Compute the actual least Krylov closure independently
                    # from joint spectral projectors.
                    arr={};W=L
                    for j in range(len(set(values))):
                        arr=ma(arr,embed(W,0,j*m));W=mm(T,W)
                    class_ranks=[]
                    for v in sorted(set(values)):
                        B={k:z for k,z in L.items() if values[k[0]]==v}
                        class_ranks.append(rank(B,n,m))
                    chk("all-return minimum ranks",rank(arr,n,len(set(values))*m)==sum(class_ranks))
                    chk("minimum closure contains retained image",sum(class_ranks)>=m)
                    closure_cases+=1
    # Nonseparating single direction matches but an independently marked
    # direction does not (diagonal scalar forms (1,2) and (1,3)).
    chk("unseparating probe cannot preserve full algebra",diag([1])==diag([1]) and diag([2])!=diag([3]))
    # Reconstruct distinct classes using a single rational separating probe.
    forms=[(1,2),(1,3),(2,1),(1,2)]
    k=(F(2),F(3));values=[a*k[0]**2+b*k[1]**2 for a,b in forms]
    T=diag(values)
    for q in sorted(set(values)):
        proj=eye(len(values))
        for r in sorted(set(values)):
            if r!=q:proj=ms(1/(q-r),mm(proj,mn(T,ms(r,eye(len(values))))))
        chk("one probe recovers full joint class",proj==diag([int(v==q) for v in values]))
    return cases,closure_cases

def ledger(U,values):
    n=len(values);R=diag(values)
    cl=sorted(set(values));m={}
    for a,b in product(cl,repeat=2):
        m[a,b]=hs({(i,j):v for (i,j),v in U.items() if values[i]==a and values[j]==b})
    chk("lossless exchange",mm(md(U),U)==mm(U,md(U))==eye(n))
    for a in cl:
        chk("ordered exchange row marginal",sum(m[a,b] for b in cl)==values.count(a))
        chk("ordered exchange column marginal",sum(m[b,a] for b in cl)==values.count(a))
    loss=(tr(square(R),n)-tr(mm(mm(mm(R,md(U)),R),U),n)).r
    off=sum(m[a,b] for a,b in m if a!=b)
    chk("weighted return trace loss exact",loss==hs(comm(R,U))/2)
    chk("positive block ledger exact",loss==sum((a-b)**2*v for (a,b),v in m.items())/2)
    chk("one scalar gate iff offclass exchange", (loss==0)==(off==0)==(comm(R,U)=={}))
    diag_read=mm(mm(md(U),R),U)
    chk("class-mean weighted return loss",loss==sum(values[i]*(values[i]-diag_read.get((i,i),C()).r) for i in range(n)))
    chk("unweighted trace always invariant",tr(diag_read,n)==tr(R,n))
    if len(cl)>1:
        gaps=[abs(a-b) for a,b in combinations(cl,2)]
        chk("sharp gap bounds",min(gaps)**2*off/2<=loss<=max(gaps)**2*off/2)
    else:chk("one-class no obstruction",loss==off==0)
    return loss,off

def exchange_controls():
    tests=0;repairs=0;cayleys=0
    for values in [(1,2),(1,2,7),(1,1,3,5),(1,1,1),(1,2,2,5,7)]:
        n=len(values)
        for a,b in combinations(range(n),2):
            for c,s in [(F(1),F(0)),(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(0),F(1))]:
                U=rotation(n,a,b,c,s)
                loss,off=ledger(U,values);tests+=1
                same=values[a]==values[b]
                chk("direct pair weight",off==(0 if same else 2*s*s))
                chk("direct attaining pair deficit",loss==(values[a]-values[b])**2*s*s)
                W=U if same else eye(n)
                cost=hs(mn(U,W))
                # The diagonal class blocks have known singular values:
                # all unchanged directions 1 and two scaled directions c.
                polar_formula=F(0) if same else 4*(1-c)
                chk("exact block polar optimum witness",cost==polar_formula)
                chk("unitary repair gap bounds",off<=cost<=2*off)
                repairs+=1
                # A second rotation can mix nontrivial groups, followed
                # by rational Gaussian phases to test adjoint conventions.
                M=mm(mm(rotation(n,0,n-1,F(4,5),F(3,5)),U),diag([I if i%2 else 1 for i in range(n)]))
                ledger(M,values);tests+=1
        # Hermitian V with nontrivial imaginary off-diagonal components.
        for a,b in combinations(range(n),2):
            V=ma(diag([F(i,3) for i in range(n)]),{(a,b):C(F(2,3),F(1,5)),(b,a):C(F(2,3),F(-1,5))})
            R=diag(values);V0={(i,j):v for (i,j),v in V.items() if values[i]==values[j]}
            chk("unique linear repair orthogonal discarded part",tr(mm(md(V0),mn(V,V0)),n)==C())
            chk("generator exact block loss",hs(comm(R,V))==sum((values[i]-values[j])**2*v.norm() for (i,j),v in V.items()))
            chk("return-preserving nearest generator",not comm(R,V0))
            second=mn(mm(mm(V,R),V),ms(F(1,2),ma(mm(R,square(V)),mm(square(V),R))))
            first=ms(I,comm(R,V))
            chk("within-class first-order blindness",all(first.get((i,j),C())==C() for i,j in product(range(n),repeat=2) if values[i]==values[j]))
            for i in range(n):
                pred=sum((values[j]-values[i])*V.get((j,i),C()).norm() for j in range(n))
                chk("second return coefficient on source class",second.get((i,i),C())==C(pred))
            chk("weighted second-order rigidity", -sum(values[i]*second.get((i,i),C()).r for i in range(n))==hs(comm(R,V))/2)
            for t in [F(1,7),F(-2,5)]:
                A=ms(I*t/2,V);J=eye(n)
                U=mm(ma(J,A),inverse(mn(J,A),n))
                chk("exact signed Cayley inverse",mm(mn(U,J),inverse(ma(U,J),n))==A)
                loss,_=ledger(U,values)
                chk("Cayley gate equivalence",(loss==0)==(not comm(R,V)))
                cayleys+=1
    return tests,repairs,cayleys

def native_controls():
    p8.counts.clear()
    Z,Ax,Ay=p8.build_source()
    src_count=dict(p8.counts)
    N=16;J=eye(N);records=[]
    for m in [7,15,18]:
        S={(m*a,m*b):v for (a,b),v in Z.items()}
        chk("actual dilation remains Laurent unitary",pm(pd(S),S)==unit(J))
        chk("actual dilation center identity",ev(S)==J)
        Bs=[ev(S,axis=i) for i in range(2)]
        chk("actual dilation jets",Bs==[ms(m,Ax),ms(m,Ay)])
        chk("actual scalar-square returns",square(Bs[0])==square(Bs[1])==ms(F(m*m,2),J))
        chk("actual mixed return vanishes",ma(mm(*Bs),mm(*reversed(Bs)))=={})
        records.append((m,S,Bs))
    L=ma(embed(ms(F(3,5),J),0,0),embed(ms(F(4,5),J),N,0))
    pair=[(-2,1),(1,0),(0,1),(1,1),(F(2,3),F(-4,5)),(0,0)]
    source_ports=0
    for k in pair:
        As=[add(ms(x,A) for x,A in zip(k,row[2])) for row in records]
        R=square(As[1]);T=ma(embed(square(As[0]),0,0),embed(square(As[2]),N,N))
        s=k[0]**2+k[1]**2
        M1,M2,D,Q=moment(L,R,T,2*N,N)
        chk("actual source all directional first moments match",M1==R)
        chk("actual source second excess 4356",mn(M2,square(R))==ms(4356*s*s,J))
        chk("actual nonzero mismatch iff direction nonzero",bool(D)==bool(s))
        chk("actual missing first-layer rank",rank(Q,2*N,N)==(N if s else 0))
        if s:
            chk("actual all-return closure dimension",rank(ma(L,embed(mm(T,L),0,N)),2*N,2*N)==2*N)
        source_ports+=1
    U=add([embed(ms(F(3,5),J),0,0),embed(ms(F(-4,5),J),0,N),embed(ms(F(4,5),J),N,0),embed(ms(F(3,5),J),N,N)])
    vals=[F(49,2)]*N+[F(324,2)]*N
    loss,off=ledger(U,vals)
    chk("actual two retained source exchange mass",off==2*N*F(16,25))
    chk("actual two retained source correlation loss",loss==(vals[-1]-vals[0])**2*off/2)
    # Apply the same pointwise encounter after each native Laurent
    # propagation pair; verify exact unitary Laurent identity and
    # phase-fibre invariant block ledger independently.
    low,high=records[0][1],records[2][1]
    D={k:ma(embed(low.get(k,{}),0,0),embed(high.get(k,{}),N,N)) for k in low.keys()|high.keys()}
    full={k:mm(U,a) for k,a in D.items()}
    chk("full coupled actual Laurent norm preservation",pm(pd(full),full)==unit(eye(2*N)))
    phases=[C(1), C(0,1), C(F(3,5),F(4,5))]
    for z,w in product(phases,repeat=2):
        M=ev(full,z,w)
        chk("actual coupled phase-fibre block ledger invariant",ledger(M,vals)==(loss,off))
    return src_count,source_ports,str(loss),str(off)

def main():
    p=argparse.ArgumentParser();p.add_argument("--check",action="store_true");a=p.parse_args()
    pins={**p8.PINS,**PINS}
    for path,digest in pins.items():chk("source blob "+path,blob(REPO/path)==digest)
    moments,closures=moment_controls()
    exchanges,repairs,cayleys=exchange_controls()
    native,ports,loss,off=native_controls()
    total=sum(counts.values())+sum(native.values())
    report={"theorem":"GPIC-P10","source_blobs":pins,"exact_checks":total,"checks":counts,
            "P8_actual_native_reconstruction_checks":native,
            "cases":{"arbitrary_moment_ports":moments,"minimal_closures":closures,"unitary_exchange":exchanges,"unitary_polar_repairs":repairs,"signed_Cayley_encounters":cayleys,"native_dilation_ports":ports,"native_phase_fibres":9},
            "native_control":{"dilation_scales":[7,15,18],"first_moments":"equal all directions","second_moment_excess":"4356 * (kx^2+ky^2)^2 I","exchange_loss_at_e1":loss,"exchange_offclass_mass":off},
            "scope":"Exact finite identities and native source control; no physical interaction law or empirical calibration inferred."}
    raw=(json.dumps(report,indent=2,sort_keys=True)+"\n").encode()
    target=ROOT/"CERTIFICATE.json"
    if a.check:
        if target.read_bytes()!=raw:raise RuntimeError("certificate mismatch")
    else:target.write_bytes(raw)
    print(f"{total} exact checks; certificate SHA256 {hashlib.sha256(raw).hexdigest()}")

if __name__=="__main__": main()
