"""Short paired reservoir-restoration diagnostic on the exact live t=18 state."""
from concurrent.futures import ProcessPoolExecutor
from math import expm1
import json
import sys
from unittest.mock import patch

import numpy as np

import run


class AtSwitch(Exception):
    pass


class Capture(run.engine.Motion):
    def __init__(self,step,refs):
        super().__init__(step,1.,refs)
        self.checkpoint = None

    def rates(self,model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt):
        if not self.angle_switched:
            return super().rates(model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt)
        self.checkpoint = dict(g=g,normals=self.net.normals.copy(),offsets=self.net.offsets*self.geo.R0,
                               fluid=fluid.copy(), row=row, stress=stress.copy(), seal=seal,
                               rho=sys._getframe(1).f_locals["rho"].copy())
        assert abs(self.net.age-run.START)<1e-10
        raise AtSwitch()


def prefix(step,refs):
    _,_,model,_,_ = refs
    m = Capture(step,refs)
    with patch.object(model,"hydraulic",m.hydraulics),patch.object(model,"move",m.move), \
         patch.object(model,"pocket_readout",m.readout),patch.object(run.base,"rates",m.rates):
        try:
            model.run(run.prior.SEED,"full",step,end=19.)
        except AtSwitch:
            return m.checkpoint,m.modes,m.blocked
    raise ValueError("Failed to capture the intervention state")


def continue_fixture(step,refs,initial,modes,blocked,replenish):
    _,_,model,_,_ = refs
    m = run.Motion(step,"both",refs)
    m.angle_switched = True
    m.modes,m.blocked = modes.copy(),blocked.copy()
    g = initial["g"]
    net = m.graph(g,initial["normals"],initial["offsets"])
    fluid = initial["fluid"].copy()
    target_bulk = fluid.copy()
    stress = initial["stress"].copy()
    native_budget = np.zeros(2)
    injected,removed = np.zeros(2),np.zeros(2)
    early_wet = []
    dt = m.small
    with patch.object(run.prior,"physical_exchange",m.held_exchange),patch.object(
            run.sparse,"ranked_routes",m.held_nomination):
        for k in range(round(1./dt)):
            t = run.START+k*dt
            owned = fluid[:,0]
            free,store,clear,width,area,mobility,rim,err = net.recover(owned,t)
            if k%round(.25/dt)==0:
                early_wet.append(int((free>=m.geo.WET).sum()))
            pressure = m.trial.radius_for_driver(model,g,owned,free,initial["rho"])
            delta,bath,q,_ = m.rates(model,g,fluid,free,pressure,mobility,clear,initial["row"],
                                      stress,initial["seal"],dt)
            m.record.flow_via_dry += net.dry_step
            net.advance(free,pressure,area,dt)
            stress += -expm1(-dt/.8)*(1.-initial["row"]["supply"]-stress)
            fluid = fluid+delta
            native_budget += bath
            if replenish:
                reset = target_bulk+net.held-fluid
                injected += np.maximum(reset,0.).sum(axis=0)
                removed -= np.minimum(reset,0.).sum(axis=0)
                fluid += reset
            if err>1e-9 or fluid[:,0].min()<-1e-12:
                raise ValueError(("Invalid matched reservoir fixture",t,err))
    residual = fluid.sum(axis=0)-target_bulk.sum(axis=0)-native_budget-injected+removed
    assert max(abs(residual))<1e-10
    assert abs(m.charged-m.released-net.inventory)<1e-10
    free,*_ = net.recover(fluid[:,0],run.START+1.)
    original_leader = int(np.argmax(target_bulk[:,0]))
    return dict(step=step,mode="replenished" if replenish else "finite",
                dry_flow_pl=m.record.flow_via_dry*run.WATER_PL, all_film_flow_pl=m.film_water*run.WATER_PL,
                external_water_in_pl=injected[0]*run.WATER_PL, external_water_out_pl=removed[0]*run.WATER_PL,
                film_water_end_pl=net.inventory*run.WATER_PL,wet_trace=early_wet+[int((free>=m.geo.WET).sum())],
                original_leader=g.pairs[original_leader],balance_error=residual.tolist())


def fixture(step):
    refs=run.base.load()
    initial,modes,blocked=prefix(step,refs)
    return [continue_fixture(step,refs,initial,modes,blocked,refill) for refill in (False,True)]


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = [row for group in pool.map(fixture,run.sparse.STEPS) for row in group]
    (run.HERE/"reservoir_fixture.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for row in rows:
        print(row)
