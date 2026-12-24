"""Replace realized net film export in live 1314 without clamping the pressure."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"2026-12-05-unsupported-film-drainage"/"run.py"
PIN = "a0bc3aed286332c3cab45aecdd29bee2eec7c625a39ecb9bab52a7ec71e4f6f0"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Pinned pressure-driven model changed")
spec = importlib.util.spec_from_file_location("unsupported_film", SOURCE)
engine = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = engine
spec.loader.exec_module(engine)

prior, sparse, base = engine.prior, engine.sparse, engine.base
START, END, WATER_PL = engine.START, engine.END, engine.WATER_PL
STEPS = sparse.STEPS
FRACTIONS = (.5,1.)
native_exchange = prior.physical_exchange


def feed_pockets(film_delta, pre_exchange, floor, fraction):
    """Replace a fraction of the actual net export, at source concentration."""
    exported = np.maximum(0.,-film_delta[:,0])
    water = fraction*exported
    concentration = (pre_exchange[:,1]+floor)/(pre_exchange[:,0]+floor)
    return np.column_stack((water, water*concentration))


class Recorder(engine.Recorder):
    def __init__(self):
        super().__init__()
        self.first_late = None

    def record(self,t,dt,net,owned,free,store,width,opened,q,rim,clear):
        super().record(t,dt,net,owned,free,store,width,opened,q,rim,clear)
        if t<START:
            return
        m = net.motion
        if t>=37.-1e-10 and self.first_late is None:
            self.first_late = (float(m.injected[0]-m.added_step),self.flow_via_dry-net.dry_step)
        if abs(2*t-round(2*t))<1e-9:
            self.inventory_trace[-1].update(
                external_pl=float(m.injected[0])*WATER_PL,
                net_donor_contacts=m.added_count, external_rate_pl_per_unit=m.added_step*WATER_PL/dt)


class Motion(engine.Motion):
    def __init__(self,step,fraction,refs):
        super().__init__(step,1.,refs)
        self.fraction = fraction
        self.record = Recorder()
        self.native_budget = np.zeros(2)
        self.injected = np.zeros(2)
        self.released_at_remap = np.zeros(2)
        self.liquid_end = np.zeros(2)
        self.added_step = 0.
        self.added_count = 0
        self.donor_water = {}
        self.highest_rate = 0.
        self.max_donors = 0
        self.first_feed = None

    def audited_exchange(self,edges,mobility,free,fluid,native_delta,floor,dt):
        delta,amount,limit = native_exchange(edges,mobility,free,fluid,native_delta,floor,dt)
        self.pending_feed = feed_pockets(delta,fluid+native_delta,floor,self.fraction)
        donors = self.pending_feed[:,0]>0.
        if donors.any():
            # The film solve already accepts only enclosed wet terminals.
            assert (free[donors]>=self.geo.WET).all()
        return delta,amount,limit

    def rates(self,*args):
        self.pending_feed = None
        delta,bath,q,limit = super().rates(*args)
        self.native_budget += bath
        self.added_step = 0.
        self.added_count = 0
        if self.pending_feed is None:
            return delta,bath,q,limit
        feed = self.pending_feed
        assert np.all(feed>=0.)
        source = self.net.g.pairs
        used = np.flatnonzero(feed[:,0])
        if len(used):
            total = feed.sum(axis=0)
            self.injected += total
            delta += feed
            bath = bath+total
            self.added_step = float(total[0])
            self.added_count = int(len(used))
            self.highest_rate = max(self.highest_rate,self.added_step/args[-1])
            self.max_donors = max(self.max_donors,self.added_count)
            if self.first_feed is None:
                self.first_feed = self.net.age
            for i in used:
                name = source[i]
                self.donor_water[name] = self.donor_water.get(name,0.)+float(feed[i,0])
        self.balance = np.maximum(self.balance,abs(delta.sum(axis=0)-bath))
        return delta,bath,q,limit


def run(step,fraction):
    refs = base.load()
    _,local,model,_,_ = refs
    motion = Motion(step,fraction,refs)
    allocator = prior.RetainingRemap(model.remap,motion.geo,lambda:motion.angle_switched,
                                     base.MARGIN,lambda:motion.net.age)

    def remap(g,h,value):
        updated,loss = allocator(g,h,value)
        motion.liquid_end = updated.sum(axis=0)
        motion.released_at_remap += loss
        return updated,loss

    name = f"{step:g}-{fraction:g}"
    print("start",name,flush=True)
    with patch.object(model,"hydraulic",motion.hydraulics),patch.object(model,"move",motion.move), \
         patch.object(model,"pocket_readout",motion.readout),patch.object(base,"rates",motion.rates), \
         patch.object(model,"remap",remap),patch.object(prior,"physical_exchange",motion.audited_exchange):
        result,_,_,_ = model.run(prior.SEED,"full",step,end=END)
    result.update(base.scores(motion,result))
    r,net = motion.record,motion.net
    last = r.individual(net.g,END,net.last_owned,net.last_free,net.last_clear,net.last_free>=motion.geo.WET)
    rows = [*r.individual_tail,last]
    error = motion.liquid_end+motion.released_at_remap-motion.native_budget-motion.injected
    np.testing.assert_allclose(error,0.,rtol=0.,atol=1e-10)
    np.testing.assert_allclose(sum(motion.donor_water.values()),motion.injected[0],rtol=0.,atol=1e-10)
    assert abs(motion.charged-motion.released-net.inventory)<1e-10
    assert max(motion.balance)<1e-12 and r.balance<1e-9 and result["snapshots"][-1]["t"]==END
    assert len(rows)==round((END-31.)/motion.small)+1
    by_donor = [[key,v*WATER_PL] for key,v in sorted(motion.donor_water.items(),key=lambda z:-z[1])]
    result.update(fraction=fraction,step=step,hydraulic_dt=motion.small,final_bulk=last,
                  trace=[*r.trace,last],tail=rows,inventory_trace=r.inventory_trace,choices=motion.choices,
                  peak_gap_nm=r.peak_gap,peak_aspect=r.peak_aspect,peak_filled=r.peak_count,
                  peak_complete_routes=r.peak_complete_routes,open_time=r.open_time,
                  peak_stored_pl=r.peak_cost*WATER_PL,final_stored_pl=net.inventory*WATER_PL,
                  charged_pl=motion.charged*WATER_PL,released_pl=motion.released*WATER_PL,
                  gross_flow_pl=motion.film_water*WATER_PL,via_dry_pl=r.flow_via_dry*WATER_PL,
                  late_via_dry_pl=(r.flow_via_dry-r.first_late[1])*WATER_PL,
                  dry_flow_time=r.active_time,net_to_final_pl=r.directed_inflow.get(last["label"],0.)*WATER_PL,
                  exchange_error=motion.balance.tolist(),reallocated_pl=float(allocator.retained[0])*WATER_PL,
                  remap_events=allocator.events,remap_error=allocator.max_residual,
                  external_pl=float(motion.injected[0])*WATER_PL,
                  late_external_pl=(float(motion.injected[0])-r.first_late[0])*WATER_PL,
                  external_to_final_pl=motion.donor_water.get(last["label"],0.)*WATER_PL,
                  native_net_water_pl=float(motion.native_budget[0])*WATER_PL,first_feed=motion.first_feed,
                  peak_supply_rate_pl_per_unit=motion.highest_rate*WATER_PL,max_donors=motion.max_donors,
                  external_by_contact=by_donor,liquid_end=motion.liquid_end.tolist(),
                  externally_added=motion.injected.tolist(),native_budget=motion.native_budget.tolist(),
                  source_balance_error=error.tolist())
    local.screen.save(HERE/"branches"/f"{name}.json",result)
    print("completed",name,last["share"],result["via_dry_pl"],result["external_pl"],flush=True)


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=4)
    args = p.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for job in as_completed([pool.submit(run,step,fraction) for step in STEPS for fraction in FRACTIONS]):
            job.result()
