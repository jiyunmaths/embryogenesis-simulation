"""Restore the full feedback loop for the selected angle/confinement settings."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import fields
import inspect
import json
from unittest.mock import patch

import numpy as np

from prepare import HERE, SOURCE, SEEDS, load
from screen import params, SlitLedger, observe_hydraulic, save


def key(seed, angle, slack, dt):
    return f"{seed}-a{angle}-w{slack:g}-dt{dt:g}"


def run(task):
    seed, angle, slack, dt = task
    model, geo = load()
    params(model, geo, angle, slack)
    ledger = SlitLedger(model)
    check = {}
    final = {}
    measure = model.pocket_readout

    def hydraulics(g, state, stress, supply, opening_load, rho, seal, dt_local, small, arm):
        t = float(inspect.currentframe().f_back.f_locals["t"])
        row = dict(supply=supply,load=opening_load,rho=rho,seal=seal)
        return observe_hydraulic(model,g,state,stress,row,small,t,dt_local,ledger)

    def observe(g, fluid, previous_wet, previous_links):
        t = float(inspect.currentframe().f_back.f_locals["t_end"])
        if t in (18.,24.,36.):
            for field in fields(g):
                check[f"{t:g}:"+field.name] = np.asarray(getattr(g,field.name))
            check[f"{t:g}:fluid"] = fluid.copy()
            if t==36.:
                final.update(zip(g.pairs,fluid[:,0].tolist()))
        return measure(g,fluid,previous_wet,previous_links)

    with patch.object(model,"hydraulic",hydraulics),patch.object(model,"pocket_readout",observe):
        record,_,sites,affine = model.run(seed,"full",dt)
    assert final and record["snapshots"][0]["n"]==1 and record["snapshots"][-1]["n"]==64
    record["cap_angle_deg"] = angle
    record["confinement_slack_percent"] = slack
    record["aperture_episodes"] = ledger.finish(final)
    record["slit_gross_total"] = ledger.gross_total
    record["slit_boundary"] = ledger.boundary_crossing
    record["slit_enclosed_edges_peak"] = ledger.max_simultaneous
    record["largest_width"] = ledger.max_width
    record["largest_area"] = ledger.max_area
    directory = HERE/"development"
    name = key(*task)
    save(directory/(name+".json"),record)
    np.savez_compressed(directory/(name+".npz"), sites=sites, affine=affine, **check)
    print(name, "completed",record["cavity"],record["snapshots"][-1]["inner_counts"],
          record["snapshots"][-1]["wet"],record["max_crossing"],flush=True)
    return name


def rerun():
    chosen = json.loads((HERE/"selection.json").read_text())["selected"]
    if not chosen:
        print("No registered screen pass; no full validation branch follows.",flush=True)
        return
    (HERE/"development").mkdir(exist_ok=True)
    cases = [(seed,p["angle"],p["slack"],dt) for p in chosen for seed in SEEDS for dt in (.5,.25)]
    with ProcessPoolExecutor(max_workers=min(8,len(cases))) as pool:
        futures = [pool.submit(run,c) for c in cases]
        for job in as_completed(futures):
            job.result()


if __name__=="__main__":
    rerun()
