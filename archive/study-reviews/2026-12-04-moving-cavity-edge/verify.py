"""Verify saved primary results independently and test geometry on analytic spheres."""
from collections import defaultdict
import csv
import json
import math

from scipy.special import betaincinv

from measure import HERE,PRE,LOCK,Q,calc,digest,kfactor

def must(v,w):
    assert math.isclose(v,w,rel_tol=0,abs_tol=2e-12),(v,w)

def main():
    docs=json.loads((HERE/"results.json").read_text())
    ref=json.loads((PRE/"results.json").read_text())
    assert docs["protocol_sha256"]==digest(HERE/"protocol.md")==LOCK
    assert docs["measurement_sha256"]==digest(HERE/"measure.py") and docs["previous_results_sha256"]==digest(PRE/"results.json")
    with (HERE/"scores.csv").open() as f: assert len(list(csv.DictReader(f)))==len(docs["scores"])==48
    assert len(docs["readings"])==54 and len(docs["inputs"])==3
    for q in Q:
        # A plane through a uniformly filled sphere has area proportional to 1-z².
        # On mapping [-1,1] onto [0,1], the coordinate has a Beta(2,2) distribution.
        must(kfactor(q),2*betaincinv(2,2,q)-1)
    errors=[]
    for rec in docs["scores"]:
        if rec["axis"]!="current_radial" or rec["q"]!=.99: continue
        threshold=str(rec["threshold"])
        a,b=[ref["frames"][i] for i in [0,1 if rec["time_h"]==3.5 else 2]]
        vals=[]
        k=1. if rec["method"]=="original_full_radius" else 2*betaincinv(2,2,.99)-1
        for frame in (a,b):
            p=frame["pockets"][threshold][0]
            er=(3*p["volume_um3"]/(4*math.pi))**(1/3)/frame["R"]
            vals.append(p["outer"]-p["e"]-k*er)
        independent=vals[1]-vals[0]
        must(independent,rec["moving_edge_residual"])
        errors.append(abs(independent-rec["moving_edge_residual"]))
    tests=[]
    for q in Q:
        k=2*betaincinv(2,2,q)-1
        for name,dr,de in [("stationary",0,0),("fixed_outer_tip_inflation",.1,0),
                           ("pure_translation",0,-.07),("moving_outer_tip_inflation",.1,-.07)]:
            p0={"centroid":.7,"rel_radius":.12,"edge":.7+k*.12}
            c=.7+de-dr
            p1={"centroid":c,"rel_radius":.12+dr,"edge":c+k*(.12+dr)}
            sc=calc(p0,p1,k)
            must(sc["moving_edge_residual"],0)
            must(sc["observed_inward"],dr-de)
            tests.append([q,name])
    report=dict(passed=True,primary_and_percentile_scores_independently_verified=len(errors),
                max_disagreement_R=max(errors),sphere_controls=len(tests),verified_quantiles=list(Q),
                measurement_sha256=digest(HERE/"measure.py"),verifier_sha256=digest(HERE/"verify.py"),
                results_sha256=digest(HERE/"results.json"),max_previous_measurement_disagreement_R=docs["prior_geometry_max_error"])
    (HERE/"verification.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__": main()
