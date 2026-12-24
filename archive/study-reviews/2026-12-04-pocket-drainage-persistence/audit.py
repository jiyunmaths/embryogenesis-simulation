"""Check nominal replay, matched starts and the hydraulic reduction."""
import json
import sys
from unittest.mock import patch

import numpy as np

from run import PUMP_SWITCH, HERE, WET, base, effective_edges, load, wet_bridge

with patch.dict(sys.modules, run=wet_bridge):
    wet_audit = load("wet_bridge_audit", WET/"audit.py")


def check_paths():
    edges = np.array([[0, 1], [1, 2], [2, 3]], dtype=int)
    conductance = np.array([.1, .2, .3])
    cases = []
    for active, terminals, target in (
        (edges[:2], [True, False, True], [[0, 2]]),
        (edges[:2], [True, False, False], []),
        (edges[:2], [True, True, True], [[0, 1],[1, 2]]),
        (edges, [True, False, False, True], [[0, 3]]),
    ):
        ed, coeff = effective_edges(active, conductance[:len(active)], np.array(terminals))
        np.testing.assert_array_equal(ed, np.array(target, dtype=int).reshape(-1, 2))
        if len(ed)==1:
            np.testing.assert_allclose(coeff, 1./np.sum(1./conductance[:len(active)]), rtol=0., atol=1e-15)
        if len(ed)==2:
            np.testing.assert_allclose(coeff, conductance[:2], rtol=0., atol=1e-15)
        cases.append(dict(wet=terminals, edge=ed.tolist(), conductance=coeff.tolist()))
    star = np.array([[0, 3], [1, 3], [2, 3]])
    ed, coeff = effective_edges(star, conductance, np.array([True,True,True,False]))
    np.testing.assert_array_equal(ed, [[0,1],[0,2],[1,2]])
    p = np.array([.09,.55,.31])
    pp = np.dot(conductance,p)/conductance.sum()
    direct = conductance*(p-pp)
    effective = coeff*(p[ed[:,0]]-p[ed[:,1]])
    flow = np.bincount(ed[:,0],effective,minlength=3)-np.bincount(ed[:,1],effective,minlength=3)
    np.testing.assert_allclose(flow,direct,rtol=0.,atol=1e-15)
    cases.append(dict(branching_junction_pressure=pp, hydraulic_residual=float(abs(flow-direct).max())))
    (HERE/"series_checks.json").write_text(json.dumps(cases, indent=2)+"\n")
    print("Series, dead-end and purely wet path checks passed")


def verify(row):
    result = wet_audit.summary(row)
    result.update({k:row[k] for k in ("retained","pump_off","peak_dry_sites","flow_via_dry",
                                      "dry_route_time","virtual_gross_after_t18","dry_route_gross")})
    assert 0.<=row["flow_via_dry"]<=row["dry_route_gross"]+1e-12<=row["virtual_gross"]+2e-12
    if not row["retained"]:
        assert row["flow_via_dry"]==row["dry_route_time"]==row["peak_dry_sites"]==0.
    if not row["retained"] and not row["pump_off"]:
        nominal = json.loads((WET/"branches"/f'{row["history"]}-{row["nominal_dt"]:g}-0.08.json').read_text())
        for key in ("snapshots","exchange_tail","exchange_trace","edge_episodes","max_water_salt_error"):
            if key in row:
                assert row[key]==nominal[key], key
        np.testing.assert_allclose([row["virtual_gross"]], [nominal["virtual_gross"]], atol=1e-14, rtol=0.)
    return result


def main():
    check_paths()
    results = []
    for h in base.SEEDS:
        for dt in (.5,.25):
            for label in ("wet","retained"):
                raw = [json.loads((HERE/"branches"/f"{h}-{dt:g}-{label}-{arm}.json").read_text()) for arm in ("on","off")]
                before_on, before_off = [[s for s in r["snapshots"] if s["t"]<=PUMP_SWITCH] for r in raw]
                assert before_on==before_off and before_on[-1]["t"]==PUMP_SWITCH
                virtual_before = [r["virtual_gross"]-r["virtual_gross_after_t18"] for r in raw]
                np.testing.assert_allclose(virtual_before[0],virtual_before[1],atol=1e-13,rtol=0.)
                for r in raw:
                    out = verify(r)
                    results.append(out)
                    print(h, dt, label, "off" if out["pump_off"] else "on",
                          *(out[k] for k in ("max_exchange_group","final_exchange_lead_count","final_wet",
                                            "final_water","final_exchange_share","final_individual_share","flow_via_dry",
                                            "max_crossing","sustained_exchange_dominance","sustained_individual_dominance",
                                            "persistent_cavity")))
    (HERE/"summary.json").write_text(json.dumps(dict(replays=results), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
