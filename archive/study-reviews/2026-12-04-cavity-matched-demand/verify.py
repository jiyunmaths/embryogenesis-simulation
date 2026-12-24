"""Verify archived paired contrasts and compare a three-compartment chain."""
import csv
import json
import math
from types import SimpleNamespace

import numpy as np

from run import HERE, PRE, LOCK, Transport, sha


def synthetic():
    chain=SimpleNamespace(
        h=1.,R=2.,n=3,a=np.array([0,1]),b=np.array([1,2]),interfacial=np.ones(2,dtype=bool),
        isfluid=np.array([False,True,False]),boundary_faces=np.array([1,0,0]))
    t=Transport(chain,2.,1.,np.inf)
    s=.3
    weights=np.array([2.,0.,1.])
    # Between tissue and cavity the half-cell resistances are 1/2 and 1/4.
    # Interface resistance is 2. The source attaches through a 1/2-cell.
    g=1/(.5+.25+2)
    q=s/4
    expected=np.linalg.solve(np.array([[2+g+2*q,-g,0],[-g,2*g,-g],[0,-g,g+q]]),[2,0,0])
    out,err,_,_=t.solve(s,weights,tol=2e-13)
    exact=float(np.max(abs(out-expected)))
    zero=t.solve(0.,weights)[0]
    assert exact<1e-12 and np.max(abs(zero-1))<1e-12
    return dict(independent_dense_error=exact,zero_uptake_error=float(np.max(abs(zero-1))),balance_error=err)


def main():
    j=json.loads((HERE/"results.json").read_text())
    assert digest_matches(j)
    with (HERE/"scores.csv").open() as f:
        rows=list(csv.DictReader(f))
    with (PRE/"scores.csv").open() as f:
        previous=list(csv.DictReader(f))
    assert len(rows)==j["rows"]
    signatures=("h_um","cavity_threshold","cortex_threshold","da","outer_P","species","ratio","P")
    prior={tuple(r[k] for k in signatures):r for r in previous}
    original_diff=[]
    for r in rows:
        capacity=float(r["capacity_ratio"])
        if r["assignment"]=="removed":
            k=tuple(r[k] for k in signatures)
            if k in prior:
                original_diff.append(abs(float(r["gain_pp_near_mean"])-float(prior[k]["total_pp_near_mean"])))
        else:
            assert abs(capacity-1)<1e-12
        a,b,c=map(float,(r["gain_pp_near_mean"],r["inert_gain_pp_near_mean"],r["transport_gain_pp_near_mean"]))
        assert math.isclose(a,b+c,abs_tol=1e-12)
    assert len(original_diff)==50 and max(original_diff)<1e-6
    budget=max(float(r[k]) for r in rows for k in ("concentration_balance_error","solid_balance_error"))
    assert budget<8e-7
    checks=dict(passed=True,previous_readouts_recovered=len(original_diff),max_previous_readout_diff_pp=max(original_diff),
                max_balance_error=budget,matched_capacity_cases=sum(r["assignment"]!="removed" for r in rows),
                synthetic=synthetic(),verifier_sha256=sha(HERE/"verify.py"))
    (HERE/"verification.json").write_text(json.dumps(checks,indent=2)+"\n")


def digest_matches(j):
    return (j["protocol_sha256"]==LOCK==sha(HERE/"protocol.md") and j["producer_sha256"]==sha(HERE/"run.py")
            and j["scores_sha256"]==sha(HERE/"scores.csv") and j["previous_scores_sha256"]==sha(PRE/"scores.csv"))


if __name__=="__main__":
    main()
