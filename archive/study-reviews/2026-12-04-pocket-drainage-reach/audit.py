"""Verify route calculations and score single-pocket dominance."""
import json
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from run import HERE, MODES, PRE, build_routes, drain, load, pressure

with patch.dict(sys.modules,run=drain.wet_bridge):
    wet_audit=load("reach_wet_audit",drain.WET/"audit.py")


def check_routes():
    graph=SimpleNamespace(edge=np.array([[0,1],[1,2],[2,3]]),length=np.full(3,.1))
    allowed=np.ones(4,dtype=bool)
    terminals=np.array([0,3])
    fixtures=[]
    for mode,k in (("hop2",0.),("hop3",.08),("routed",.08),("series",.08/3),("series-low",.008/3)):
        paths,g,hops=build_routes(graph,allowed,terminals,mode)
        if k:
            np.testing.assert_array_equal(paths,[[0,3]])
            np.testing.assert_array_equal(hops,[3.])
            np.testing.assert_allclose(g,k,rtol=0.,atol=1e-15)
        else:
            assert not len(paths)
        fixtures.append(dict(mode=mode,conductance=g.tolist(),hops=hops.tolist()))
    safe=allowed.copy()
    safe[1]=False
    for mode in ("routed","series"):
        assert not len(build_routes(graph,safe,terminals,mode)[0])
    diamond=SimpleNamespace(edge=np.array([[0,1],[1,3],[0,2],[2,3]]),length=np.full(4,.1))
    paths,g,hops=build_routes(diamond,allowed,terminals,"series")
    np.testing.assert_array_equal(paths,[[0,3]])
    np.testing.assert_allclose(g,.08,rtol=0.,atol=1e-15)
    fixtures.append(dict(mode="two parallel two-edge paths",conductance=g.tolist(),hops=hops.tolist()))
    (HERE/"route_checks.json").write_text(json.dumps(fixtures,indent=2)+"\n")


def before_switch(row):
    return [s for s in row["snapshots"] if s["t"]<=pressure.START]


def audit_row(row):
    z=wet_audit.summary(row)
    z.update({k:row[k] for k in ("routing","curvature_factor","flow_by_hops","last_connected","pressure_audit")})
    amount=sum(z["flow_by_hops"].values())
    np.testing.assert_allclose(amount,row["pressure_audit"]["flow"],atol=1e-11,rtol=0.)
    if row["routing"].startswith("hop"):
        assert all(int(k)<=int(row["routing"][3:]) for k in z["flow_by_hops"])
    if row["history"]==1314:
        ref=json.loads((PRE/"branches"/f'{row["nominal_dt"]:g}-4-all.json').read_text())
        assert before_switch(row)==before_switch(ref)
        if row["curvature_factor"]==4.:
            assert row["anchors_at_switch"]==ref["anchors_at_switch"]
        if row["routing"]=="ideal":
            for key in ("snapshots","exchange_trace","exchange_tail","edge_episodes","pressure_audit","pressure_trace",
                        "virtual_gross","last_connected"):
                assert row[key]==ref[key],key
    final=row["exchange_tail"][-1]
    z.update(winner=final["individual"],original_physical_crossings_before_t18=max(
        s["crossing"] for s in row["snapshots"] if s["t"]<=pressure.START))
    return z


def main():
    check_routes()
    outcomes=[]
    for f in sorted((HERE/"branches").glob("*.json")):
        z=audit_row(json.loads(f.read_text()))
        outcomes.append(z)
        print(f.stem,*[z[k] for k in ("final_wet","final_water","final_individual_share","tail_min_individual",
                   "final_exchange_share","last_connected","max_crossing","sustained_individual_dominance","persistent_cavity")])
    tested={z["routing"] for z in outcomes if z["history"]==1314 and z["curvature_factor"]==4.}
    assert tested==set(MODES) and all(sum(z["history"]==1314 and z["curvature_factor"]==4. and z["routing"]==m
                                        for z in outcomes)==2 for m in MODES)
    passed=[]
    for mode in MODES:
        pair=[z for z in outcomes if z["history"]==1314 and z["curvature_factor"]==4. and z["routing"]==mode]
        if all(z["sustained_individual_dominance"] for z in pair) and pair[0]["winner"]==pair[1]["winner"]:
            passed.append(mode)
    selected=[m for m in ("series-low","series") if m in passed]
    transfer=[]
    if selected:
        for step in (.5,.25):
            controls=[HERE/"branches"/f"1315-{step:g}-{selected[0]}-{factor}.json" for factor in (1,4)]
            if all(q.exists() for q in controls):
                a,b=(json.loads(q.read_text()) for q in controls)
                assert before_switch(a)==before_switch(b)
                assert {s["t"] for s in before_switch(a)} and before_switch(a)[-1]["t"]==pressure.START
                transfer.append(step)
    (HERE/"summary.json").write_text(json.dumps(dict(replays=outcomes,passing=passed,
                     series_nomination=selected[0] if selected else None, transfer_prefix_checked=transfer),indent=2,allow_nan=False)+"\n")
    print("Passing conditions",passed,"Series nomination",selected[:1])


if __name__=="__main__":
    main()
