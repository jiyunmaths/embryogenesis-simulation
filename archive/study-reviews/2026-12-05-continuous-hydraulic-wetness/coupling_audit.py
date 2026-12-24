"""Quantify whether the retained cavity gains water or is merely retained."""
import importlib.util
import json
from pathlib import Path
import pickle
import sys
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("wetness_coupling_driver",HERE/"run.py")
run=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=run
spec.loader.exec_module(run)


def main():
    reference=json.loads((HERE/"shared-report-0.001/replay/branches/0.005.json").read_text())
    identity=tuple(reference["final"]["label"])
    event=next(e for e in reference["persistent_events"] if tuple(e["compartment"])==identity)
    former=tuple(event["old_contact"])
    totals=dict(native=np.zeros(2),all_rates=np.zeros(2))
    native=run.native_rates
    rates=run.Motion.rates
    def index(g,t):
        key=former if t<event["t"] else identity
        return g.pairs.index(key)
    def observed_native(*args,**kwargs):
        answer=native(*args,**kwargs)
        m=run.ACTIVE
        totals["native"]+=answer[0][index(args[1],m.net.age)]
        return answer
    def observed_rates(m,*args):
        answer=rates(m,*args)
        totals["all_rates"]+=answer[0][index(args[1],m.net.age)]
        return answer
    folder=HERE/"coupling-replay"
    folder.mkdir(exist_ok=True)
    with patch.object(run,"HERE",folder),patch.object(run,"native_rates",observed_native), \
         patch.object(run.Motion,"rates",observed_rates):
        run.task((.005,.001))
    repeated=json.loads((folder/"shared-report-0.001/replay/branches/0.005.json").read_text())
    assert repeated==reference,"Coupling instrumentation changed the replay"
    m=run.ACTIVE
    with (HERE/"common_state.pkl").open("rb") as file: initial=pickle.load(file)["checkpoint"]
    before=initial["motion"]
    old_film=before["record"]["directed_inflow"].get(former,0.)
    old_supply=before["state"]["donor_water"].get(former,0.)
    window_film=m.record.directed_inflow.get(identity,0.)-old_film
    window_supply=m.donor_water.get(identity,0.)-old_supply
    net=m.net
    i=net.g.pairs.index(identity)
    edge=np.flatnonzero((net.g.edge==i).any(axis=1))
    active=np.intersect1d(edge,net.active_edges)
    owned_before=initial["fluid"][initial["g"]["pairs"].index(former)]
    owned_after=np.asarray(repeated["fluid"])[i]
    r=net.g.radius(np.array([net.last_free[i]]))[0]
    report=dict(reference_identical=True,native_water_window_pl=float(totals["native"][0])*run.donor.WATER_PL,
        film_net_window_pl=window_film*run.donor.WATER_PL,external_window_pl=window_supply*run.donor.WATER_PL,
        owned_initial_pl=float(owned_before[0])*run.donor.WATER_PL,owned_final_pl=float(owned_after[0])*run.donor.WATER_PL,
        owned_change_window_pl=float(owned_after[0]-owned_before[0])*run.donor.WATER_PL,
        remap_or_ownership_residual=(owned_after-owned_before-totals["all_rates"]).tolist(),
        final_geometric_links=len(edge),final_safe_links=int(net.safe[edge].sum()),
        final_active_film_links=len(active),final_filled_film_links=int(np.count_nonzero(net.bank[active,0])),
        inherited_area=float(net.g.areas[i]),cap_footprint_area=float(np.pi*r*r),
        inherited_to_footprint_area_ratio=float(net.g.areas[i]/(np.pi*r*r)),
        reference_port_conductance=float(net.port_reference[i]))
    run.common.write(HERE/"coupling-summary.json",report)
    print(json.dumps(report,indent=2))


if __name__=="__main__": main()
