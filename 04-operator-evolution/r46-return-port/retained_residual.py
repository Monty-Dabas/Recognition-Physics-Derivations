"""RCD complementary-residual audit on the frozen R46 ideal ladder fixtures."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json

SOURCE=Path(__file__).with_name("CERTIFICATE.json")
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def solve_ladder(n,s,g):
    if not 1<=n<=100 or s<=0 or g<=0: raise ValueError("positive finite ladder required")
    tail=F(0)
    ys=[]
    for _ in range(n):
        tail=(g+tail)/(1+s*(g+tail)); ys.append(tail)
    v=[F(1)]
    for y in reversed(ys):
        v.append(v[-1]*(1-s*y))
    return v

def energy(v,s,g):
    return sum((a-b)**2/s for a,b in zip(v,v[1:]))+g*sum(x*x for x in v[1:])

def residual(v,s,g):
    return [(v[j]-v[j-1])/s+g*v[j]+((v[j]-v[j+1])/s if j+1<len(v) else 0)
            for j in range(1,len(v))]

def audit_state(v,star,s,g):
    if v[0]!=star[0] or any(residual(star,s,g)): raise ValueError("invalid reference equilibrium")
    d=[a-b for a,b in zip(v,star)]
    gap=energy(v,s,g)-energy(star,s,g)
    cost=energy(d,s,g)
    r=residual(v,s,g)
    if gap!=cost or gap!=dot(d[1:],r): raise AssertionError("complementary residual identity failed")
    return {"port":(v[0]-v[1])/s,"energy_excess":gap,"residual_nonzero":any(r)}

def run():
    raw=SOURCE.read_bytes()
    source=json.loads(raw)
    if source["data_kind"]!="DECLARED_IDEAL_COMPONENT_FIXTURE_NOT_MEASUREMENTS": raise ValueError("unexpected data class")
    rows=[]
    for p in source["predictions"]:
        # R46.2 uses reference resistor 1000 ohms in the published fixture.
        s=F(p["series_ohm"])/1000; g=1000/F(p["shunt_ohm"]); n=p["sections"]
        star=solve_ladder(n,s,g)
        base=audit_state(star,star,s,g)
        if base["port"]!=F(p["finite_open_response"]) or base["energy_excess"]!=0 or base["residual_nonzero"]:
            raise AssertionError("R46 port replay failed")
        controls=[]
        for j in range(1,n+1):
            for eta in (F(-1,100),F(1,100)):
                v=star.copy(); v[j]+=eta
                z=audit_state(v,star,s,g)
                if not z["residual_nonzero"] or z["energy_excess"]<=0: raise AssertionError("missed nonstationary state")
                if (z["port"]==base["port"])!=(j!=1): raise AssertionError("wrong port distinction")
                controls.append({"node":j,"delta_v":eta,"port_unchanged":z["port"]==base["port"],
                                 "energy_excess":z["energy_excess"]})
        rows.append({"id":p["id"],"sections":n,"port":base["port"],"controls":controls})
    return {"schema":"r46-retained-residual/1","data_kind":source["data_kind"],"source_byte_sha256":sha256(raw).hexdigest(),
            "settings":rows,"perturbation_count":sum(len(r["controls"]) for r in rows),
            "port_blind_count":sum(c["port_unchanged"] for r in rows for c in r["controls"])}

def self_test():
    x=run()
    assert len(x["settings"])==4 and x["perturbation_count"]==160 and x["port_blind_count"]==152
    assert all(c["energy_excess"]>0 for r in x["settings"] for c in r["controls"])
    s,g=F(2),F(3)
    v=solve_ladder(2,s,g)
    assert audit_state(v,v,s,g)["energy_excess"]==0
    for bad in (0,-1):
        try: solve_ladder(2,F(bad),g)
        except ValueError: pass
        else: raise AssertionError("nonpositive conductance accepted")

if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:
        self_test()
        print("PASS: R46 baseline and complementary residual controls")
    else:
        print(json.dumps(run(),default=str,sort_keys=True,indent=2))
