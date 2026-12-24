"""Lock within-burst predictions using only the already measured end volumes."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from benchmarks.blastocyst_power_network import J_PUMP, pv_laws

PRIOR = HERE.parent / "2026-12-02-e2-drainage"
LOCK = "c6e5f579572e68430846542498252ffedd6590de422c10057d7e6366dd8b9339"
OLD_LOCK = "af47d9ea8aad62fa995877cde7960e6a8799cb9623834f0885d12470d4b04d51"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def load(p):
    return json.loads(p.read_text())

def save(p,obj):
    temp=p.with_suffix(".tmp")
    temp.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    temp.replace(p)

assert digest(HERE/"protocol.md")==LOCK and digest(PRIOR/"predictions.json")==OLD_LOCK
old=load(PRIOR/"predictions.json")
arm,=[r for r in old["records"] if r["score"]["strict"]]
scale,pump,soft=arm["params"]
clock=old["clock"]
initial_a=old["measurements"]["1.8"][0][0]
g=old["g0"]
endpoints=load(PRIOR/"extra_images.json")["images"][-1]["readouts"]
start,stop=map(np.array,(endpoints["1.8"]["before"],endpoints["1.8"]["tissue"]["volumes"]))
times=np.arange(31)/6
weights=np.maximum(.25,abs(stop-start))

def flux(v):
    p,_,active,_=pv_laws(np.asarray(v),np.array([2.,2.*soft]))
    a,b=active * J_PUMP * np.array([1.,pump])/clock
    return a,b,g*scale*v[0]/initial_a*(p[0]-p[1])/clock

def solve(k,b,method):
    def fun(t,y):
        sa,sb,q=flux(y[:2])
        return [sa-k*q,b*sb+k*q,sa,b*sb,k*q]
    sol=solve_ivp(fun,[0.,5.],[*start,0.,0.,0.],t_eval=times,method=method,rtol=1e-10,atol=1e-12)
    assert sol.success and (sol.y[:2]>0).all()
    a,v,sa,sb,q=sol.y
    budget=max(np.max(abs(a-start[0]-sa+q)),np.max(abs(v-start[1]-sb-q)))
    assert budget<1e-8
    return sol.y[:2].T,float(budget)

def main():
    record={}
    for name,free in (("unchanged",()),("transfer",(0,)),("supply",(1,)),("both",(0,1))):
        def factors(values):
            pair=np.ones(2)
            pair[list(free)]=values
            return pair
        def err(z):
            values,_=solve(*factors(z),"DOP853")
            return (values[-1]-stop)/weights
        z=least_squares(err,np.full(len(free),.7),bounds=(0.,1.),gtol=1e-12,ftol=1e-12,xtol=1e-12).x if free else []
        k,b=factors(z)
        values,budget=solve(k,b,"Radau")
        check,_=solve(k,b,"BDF")
        diff=np.max(abs(values-check))
        assert diff<1e-6
        record[name]=dict(k=k,b=b,volumes=values.tolist(),budget_pL=budget,solver_difference_pL=diff)
    record["straight_line"]=dict(volumes=(start+(stop-start)*times[:,None]/5).tolist())
    p=HERE/"forecasts.json"
    data=dict(protocol=LOCK,prior=OLD_LOCK,known_endpoints=digest(PRIOR/"extra_images.json"),
              time_min=(60+times).tolist(),weights=weights.tolist(),arms=record)
    if p.exists(): assert load(p)==data
    else: save(p,data)
    stamp=HERE/"forecasts.sha256"
    if stamp.exists(): assert stamp.read_text().strip()==digest(p)
    else: stamp.write_text(digest(p)+"\n")
    for name,r in record.items():
        print(name,r.get("k"),r.get("b"),r["volumes"][-1])

if __name__=="__main__":
    main()
