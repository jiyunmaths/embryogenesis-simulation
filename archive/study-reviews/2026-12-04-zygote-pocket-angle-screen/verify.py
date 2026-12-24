"""Check screen bookkeeping, nominate refinements, and compare developmental paths."""
import json
from pathlib import Path

import numpy as np

from prepare import HERE, SOURCE, SEEDS, load
from screen import params, SlitLedger, observe_hydraulic, MIN_DURATION, MIN_TRANSFER, save


def check_transfer():
    model, geo = load()
    params(model, geo,45,.80)
    prior = HERE.parent/"2026-12-04-zygote-cavity-merger"
    with np.load(prior/"geometry_1311.npz") as z:
        a = np.c_[z["i"],z["j"]]
        pairs = [tuple(p) for p in z["pairs"].tolist()]
        n = len(pairs)
        normal = z["normal"]
        cos = abs(normal @ geo.N0.T)
        radius = (1+geo.CAP_HEIGHT**2)/(2*geo.CAP_HEIGHT)
        shift = radius-geo.CAP_HEIGHT
        slope = np.where(cos>=shift/radius, radius-shift*cos, np.sqrt(np.maximum(0.,1-cos**2)))
        geom = geo.Contacts(np.zeros((n,2),int),pairs,z["x"],normal,z["areas"],np.zeros(n,bool),
                            a,z["length"],np.c_[z["p"],z["q"]],np.c_[z["d"],z["e"]],
                            1-z["x"] @ geo.N0.T,slope,float(z["hull_volume"]))
    event = next(x for x in json.loads((prior/"merger_audit.json").read_text()) if x["dt"]==.02 and x["phase"]=="aperture")
    i,j = [pairs.index(tuple(p)) for p in event["contacts"]]
    e, = np.flatnonzero((a[:,0]==i)&(a[:,1]==j))
    v = np.zeros((n,2))
    v[[i,j],0] = event["volume_percent"]
    _,_,flow = geom.apertures(v[:,0])
    f, s = v[[i,j],0]
    k = 45*(.025+model.FILM)**(4/3)
    pres = .25+1.5*np.array([f,s])+k*((np.array([f,s])+model.FILM)**(-1/3)-model.FILM**(-1/3))
    assert min(pres)>0 and pres[0]>pres[1]
    expected = float(flow[e]*(pres[0]-pres[1])*f/(f+model.FILM)*.025)
    assert expected>0
    no = np.zeros(n)
    ledger = SlitLedger(model)
    out,_,budget,limiter,_ = observe_hydraulic(model,geom,v,no.copy(),
                                               dict(supply=no,load=no,rho=no,seal=.9),
                                               .025,0.,.025,ledger)
    assert limiter==1.
    np.testing.assert_allclose(ledger.gross_total,expected,rtol=1e-13)
    np.testing.assert_allclose(out.sum(axis=0)-v.sum(axis=0),budget,atol=1e-13)
    return dict(expected=expected,recorded=ledger.gross_total)


def summary(raw):
    e = [x for x in raw["episodes"] if x["measurable"]]
    return dict(seed=raw["seed"],angle=raw["angle"],slack=raw["slack"],phase=raw["phase"],dt=raw["dt"],
                qualifies=raw["qualifies"],persistent=raw["persistent"],boundary=raw["boundary"],
                min_clearance=raw["min_clearance"],max_width=raw["max_width"],max_area=raw["max_area"],
                best_footprint_margin=raw["best_footprint_margin"],gross_all_slits=raw["gross_all_slits"],
                measurable=len(e), longest=max((x["duration"] for x in e),default=None),
                best_transfer=max(e,key=lambda x:x["gross"]) if e else None,
                total_water=raw["total_water"],wet=raw["wet"],pools=raw["pools"],largest=raw["largest"])


def developmental_record(path):
    a = json.loads(path.read_text())
    b = json.loads((SOURCE/f"branches/{a['seed']}-full-{a['dt']:g}.json").read_text())
    x,y = a["snapshots"][-1],b["snapshots"][-1]
    base = dict(zip(y["addresses"],y["labels"]))
    assert x["n"]==y["n"]==64 and a["division"]==b["division"]
    eligible = a["families"]
    return dict(seed=a["seed"],angle=a["cap_angle_deg"],slack=a["confinement_slack_percent"],dt=a["dt"],
                cavity=a["cavity"],inner=x["inner_counts"],eligible=len(eligible),
                daughters_retained=sum(f["continued"] for f in eligible),day_labels_equal=sum(
                    base[k]==label for k,label in zip(x["addresses"],x["labels"])),
                first_wet=a["first_wet"],wet=x["wet"],pools=x["pools"],share=x["share"],water=x["water"],
                boundary=max(a["max_crossing"],a["slit_boundary"]),minimum_clearance=x["lead_clearance"],
                axis_ratio=x["env_axis"],axis_peak=max(f["env_axis"] for f in a["snapshots"]),
                episodes=len(a["aperture_episodes"]),
                measurable=sum(e["measurable"] for e in a["aperture_episodes"]),
                slit_gross_total=a["slit_gross_total"],max_ligand_error=a["max_ligand_error"],
                water_salt_error=a["water_salt_error"],elapsed=a["elapsed"])


def main():
    coarse = json.loads((HERE/"screen_primary.json").read_text())
    fine = json.loads((HERE/"screen_refined.json").read_text())
    decision = json.loads((HERE/"selection.json").read_text())
    assert len(coarse)==54
    for r in coarse+fine:
        expected = any(e["duration"]>=MIN_DURATION-1e-9 and e["gross"]>=MIN_TRANSFER for e in r["episodes"])
        assert r["qualifies"] == (expected and not r["boundary"])
        assert max(r["max_budget_error"])<1e-8
        assert len(r["snapshots"])>20 and r["snapshots"][-1]["t"]==36.
    candidates = [developmental_record(p) for p in sorted((HERE/"development").glob("*.json"))]
    assert len(candidates)==len(decision["selected"])*4
    save(HERE/"summary.json",dict(primary=[summary(r) for r in coarse],refined=[summary(r) for r in fine],
                                  outcomes=decision,development=candidates,slit_audit=check_transfer(),
                                  screen_budget_max=max(max(r["max_budget_error"]) for r in coarse+fine)))


if __name__=="__main__":
    main()
