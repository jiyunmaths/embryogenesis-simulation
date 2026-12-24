"""Audit phase ordering, analytic thresholds and the angular controls."""
import json
import math

import numpy as np

from run import HERE,LOCK,Contact,digest


def main():
    result=json.loads((HERE/"results.json").read_text())
    assert result["protocol_sha256"]==LOCK==digest(HERE/"protocol.md")
    assert result["producer_sha256"]==digest(HERE/"run.py")
    audit=[];analytic_wet_wait=[]
    for row in result["conditions"]:
        audit.extend(row["audit"].values())
        p=Contact(**row["parameters"])
        opened,wet,inflated=(row[x] for x in ("open_time","water_start","inflation_time"))
        if wet is not None:
            assert wet>opened
            if inflated is not None: assert inflated>wet
            if opened>=3 or row["supply"]==[1.,1.] or p.pump_exponent==0:
                p_osm=row["final_pump"]/p.solute_permeability
                expected=-p.film_volume/p.solute_permeability*math.log1p(-p.basal_pressure/p_osm)
                analytic_wet_wait.append(abs((wet-opened)-expected))
        assert row["budget_error"]<1e-8
        if opened is None: assert row["final_volume"]==0 and row["cumulative_osmolyte_secreted"]==0
    control=next(x for x in result["conditions"] if x["name"]=="pump_off")
    assert control["open_time"] is not None and control["water_start"] is None and control["final_volume"]==0
    assert max(analytic_wet_wait)<1e-6
    directions=np.array(result["symmetry"]["angular_coordinates"])
    assert np.max(abs(directions.mean(axis=0)))<1e-12
    assert np.max(abs(directions.T@directions/len(directions)-np.eye(3)/3))<1e-12
    for case in result["symmetry"]["cases"]:
        if case["seed"] is None:
            assert case["opened"] in (0,len(directions))
            assert len(case["first_contacts"])==case["opened"]
        if case["largest_share"] is not None:
            assert case["resolved"]>1 and case["largest_share"]<.8
    record=dict(passed=True,conditions=len(result["conditions"]),max_clock_or_state_audit_difference=max(audit),
        max_water_onset_error_vs_analytic=max(analytic_wet_wait),
        max_budget_error=max(x["budget_error"] for x in result["conditions"]),
        angular_cases=len(result["symmetry"]["cases"]),score_sha256=digest(HERE/"results.json"))
    (HERE/"verification.json").write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
