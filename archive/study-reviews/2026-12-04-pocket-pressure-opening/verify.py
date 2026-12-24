"""Independently check the fixed-wall reduction and join the matched reports."""
import json

import numpy as np

from run import HERE, START, Local, references, case_file, assess, screen


def test_fixed(row):
    model,geo,neck = references()
    local = Local(model,geo,neck,row["seed"],row["setup"],row["intervals"])
    last = row["checkpoints"][-1]
    fluid,_,budget,*_ = model.hydraulic(local.g,local.initial.copy(),local.stress.copy(),local.row["supply"],
                                       local.row["load"],local.row["rho"],local.row["seal"],last["t"]-START,
                                       row["dt"],model.ARMS["full"])
    diff = max(abs(float(fluid[:,0].sum())-last["whole_water"]),
               abs(float(fluid[local.receiver,0])-last["receiver_water"]),
               abs(float(fluid[local.donor,0])-last["donor_water"]))
    assert diff < 1e-11
    assert row["gross"]==0. and row["net"]==0. and row["tag_ever"]==0.
    return dict(seed=row["seed"],setup=row["setup"],dt=row["dt"],difference=diff)


def main():
    all_rows = [json.loads(p.read_text()) for p in sorted((HERE/"branches").glob("*.json"))]
    audits = []
    report = []
    for r in all_rows:
        h,s,a,dt,n = (r[k] for k in ("seed","setup","arm","dt","intervals"))
        assert max(r["budget"])<1e-8 and r["storage_budget"]<1e-10
        assert r["gross"]+1e-15>=abs(r["net"]) and r["tag_ever"]<=r["gross"]+1e-12
        if a=="fixed":
            audits.append(test_fixed(r))
        elif h==1314 and s in ("tight","native") and a in ("press","stiff"):
            assert r["checkpoints"][0]["area"]==0. and r["checkpoints"][0]["traction"]>0.
        f = json.loads(case_file((h,s,"fixed",dt,n)).read_text())
        entry = assess(r,f)
        first,last = r["checkpoints"][0],r["checkpoints"][-1]
        entry.update(start_force=first["traction"],start_pressure=first["owner_pressure"],
                     start_receiver=first["receiver_water"],start_donor=first["donor_water"],
                     terminal_receiver=last["receiver_water"],
                     terminal_gain=last["receiver_water"]-f["checkpoints"][-1]["receiver_water"] if r["completed"] else None,
                     tag_ever=r["tag_ever"],min_clearance=min(k["pair_clearance"] for k in r["checkpoints"]))
        report.append(entry)
    comparisons = []
    for h,s,a in sorted({(r["seed"],r["setup"],r["arm"]) for r in report}):
        first,fine = sorted((r for r in report if (r["seed"],r["setup"],r["arm"])==(h,s,a)),
                            key=lambda r:-r["dt"])
        comparisons.append(dict(seed=h,setup=s,arm=a,pass_agreement=first["press_pass"]==fine["press_pass"],
                                open_agreement=(first["first"] is None)==(fine["first"] is None),
                                net_difference=abs(first["net"]-fine["net"]),
                                tag_difference=abs(first["terminal_tag"]-fine["terminal_tag"])))
    screen.save(HERE/"verification.json",dict(rows=report,comparisons=comparisons,fixed_audit=audits,
                                              mass_balance=max(max(r["budget"]) for r in all_rows),
                                              storage_balance=max(r["storage_budget"] for r in all_rows)))


if __name__=="__main__":
    main()
