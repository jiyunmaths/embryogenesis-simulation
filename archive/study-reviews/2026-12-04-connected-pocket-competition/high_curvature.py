"""Test stronger curvature after freezing the initial nine-ratio sweep."""
import json
from run import HERE,conductance,digest,initial,inputs,score,simulate,topology


def main():
    lock=(HERE/"high_curvature_protocol.sha256").read_text().split()[0]
    assert digest(HERE/"high_curvature_protocol.md")==lock
    p=inputs()
    rows=[];clocks=[]
    for name in ("nearest","all_pairs"):
        A=conductance(p["directions"],name)
        for ratio in (6.,10.,16.):
            for seed in range(12):
                x=initial(p,seed,.002)
                v,m=simulate(p,x,A,ratio)
                q=score(v,m,p,ratio)
                assert q["water_error"]<1e-9 and q["solute_error"]<1e-9 and q["largest_energy_increase"]<1e-7
                q["wet_components"]=topology(A,q["survivors"])
                rows.append(dict(graph=name,ratio=ratio,seed=seed,**q))
                if seed==0:
                    v,m=simulate(p,x,A,ratio,"BDF",rtol=2e-10,atol=2e-13,amount=True,max_step=1.)
                    a=score(v,m,p,ratio)
                    assert a["persistent_dominance"]==q["persistent_dominance"]
                    assert a["first_dominance_t"]==q["first_dominance_t"]
                    assert a["wet_final"]==q["wet_final"]
                    assert abs(a["final_share"]-q["final_share"])<1e-6
                    clocks.append(dict(name=name,ratio=ratio,error=abs(a["final_share"]-q["final_share"]),
                                       solute_error=a["solute_error"]))
    critical={str(m):((12*p["mean"]/m+p["film"])/(p["mean"]+p["film"]))**(4/3) for m in (12,6,4,3,2)}
    obj=dict(protocol_sha256=lock,base_results_sha256=digest(HERE/"results.json"),producer_sha256=digest(HERE/"high_curvature.py"),
             equal_survivor_thresholds=critical,checks=clocks,cases=rows)
    (HERE/"high_curvature.json").write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
