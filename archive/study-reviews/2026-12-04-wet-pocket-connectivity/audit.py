"""Audit the closed water budget and distinguish transport from physical merging."""
import json

import numpy as np

from run import BRIDGES, HERE, PRIOR, base, load

verification = load("prior_closure_audit", PRIOR/"verify.py")


def window(tail, *, physical_clear):
    leading = [set(map(tuple, r["leading"])) for r in tail]
    shares_ok = all(r["connected_share"]>=.8 and r["leading_clear"]>=base.MARGIN for r in tail)
    connected = physical_clear and shares_ok and all(a & b for a,b in zip(leading[:-1], leading[1:]))
    largest = tail[-1]["individual"]
    individual = (physical_clear and largest is not None
                  and all(r["individual_share"]>=.8 and r["individual_clear"]>=base.MARGIN
                          and r["individual"] == largest for r in tail))
    return connected, individual


def summary(row):
    info = verification.audit(row)
    step = row["hydraulic_dt"]
    tail = row["exchange_tail"]
    np.testing.assert_allclose([r["t"] for r in tail], np.linspace(31., 36., round(5./step)+1), rtol=0., atol=1e-12)
    assert all(0. <= t["individual_share"] <= t["connected_share"]+1e-12 <= 1.+2e-12 for t in tail)
    assert all(0<=len(t["leading"])<=t["group_size"]<=t["wet"] for t in tail)
    last = tail[-1]
    assert last["wet"] == row["snapshots"][-1]["wet"]
    assert last["water"] == row["snapshots"][-1]["water"]
    if row["bridge_strength"] == 0.:
        baseline = json.loads((PRIOR/"branches"/f'{row["history"]}-{row["nominal_dt"]:g}-0.25.json').read_text())
        assert row["virtual_gross"]==0. and all(row[k]==baseline[k] for k in baseline)
        assert last["connected_share"] == row["snapshots"][-1]["share"]
    physical_clear = not row["neck_failures"] and row["max_crossing"]==0
    connected, individual = window(tail, physical_clear=physical_clear)
    return dict(info, bridge_strength=row["bridge_strength"], virtual_gross=row["virtual_gross"],
                max_exchange_group=row["maximum_exchange_group"], time_exchange_group_three=row["time_exchange_group_three"],
                final_exchange_share=last["connected_share"], final_individual_share=last["individual_share"],
                final_exchange_lead_count=len(last["leading"]), final_crossing=row["snapshots"][-1]["crossing"],
                final_wet=last["wet"], tail_min_individual=min(r["individual_share"] for r in tail),
                tail_min_connected=min(r["connected_share"] for r in tail),
                tail_max_connected=max(r["connected_share"] for r in tail),
                tail_max_individual=max(r["individual_share"] for r in tail),
                sustained_exchange_dominance=connected, sustained_individual_dominance=individual)


def main():
    results = []
    for h in base.SEEDS:
        for strength in BRIDGES:
            for dt in (.5, .25):
                path = HERE/"branches"/f"{h}-{dt:g}-{strength:g}.json"
                r = summary(json.loads(path.read_text()))
                results.append(r)
                print(h, strength, dt, *(r[k] for k in ("max_exchange_group", "time_exchange_group_three",
                      "final_wet", "final_exchange_share", "final_individual_share", "virtual_gross",
                      "max_crossing", "sustained_exchange_dominance", "sustained_individual_dominance",
                      "persistent_cavity")))
    (HERE/"summary.json").write_text(json.dumps(dict(replays=results), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
