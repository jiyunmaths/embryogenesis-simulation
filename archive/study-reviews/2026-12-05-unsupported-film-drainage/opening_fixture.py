"""Compare dry start, released prefill and supported films under identical frozen heads."""
import json
import numpy as np

import run


def fixture(row,normals,offsets,step,load,mode,refs):
    g = row["g"]
    motion = run.Motion(step,load,refs)
    motion.angle_switched = True
    net = motion.graph(g,normals,offsets)
    fluid = row["fluid"]
    free = fluid[:,0]
    clear = g.clearance(g.radius(free))
    lead,paths = run.sparse.ranked_routes(g,g.edge,net.safe,net.inverse_mobility,free,clear,
                                         motion.geo.WET,motion.cap)
    motion.plan = [(donor,[net.keys[e] for e in chain]) for donor,chain in paths]
    net.configure()
    j = g.pairs.index(lead)
    dt = motion.small
    ix = net.active_edges
    if mode!="dry-start":
        net.bank[ix,0] = np.minimum(.1,net.max_gap[ix])*net.cross_area[ix]
        net.refresh_storage()
    start_water = net.inventory
    water_to_leader = 0.
    dry_flow = 0.
    at_end = None
    complete_time = 0.
    for _ in range(round(1./dt)):
        edges,mobility,dry,h,p,suppliers = net.state(free,clear)
        a,b = edges.T
        flow = mobility*(p[a]-p[b])
        to_leader = float(flow[b==j].sum()-flow[a==j].sum())
        water_to_leader += dt*to_leader
        dry_flow += dt*float(dry@abs(flow))
        complete_time += dt*(net.gap_stats[3]>0)
        at_end = dict(lead_pl_per_unit=to_leader*run.WATER_PL,
                      completed_routes=net.gap_stats[3],
                      median_gap_nm=net.gap_stats[1], max_gap_nm=net.gap_stats[0])
        if mode!="supported":
            debit = np.zeros_like(fluid)
            net.change(h,p,suppliers,free,fluid,debit,motion.model.FILM,dt)
            np.testing.assert_allclose(debit.sum(axis=0),0.,rtol=0.,atol=1e-13)
    assert abs(start_water+motion.charged-motion.released-net.inventory)<1e-10
    return dict(t=row["t"],step=step,load=load,mode=mode,candidates=len(paths),
                full_route_time=complete_time,cumulative_lead_pl=water_to_leader*run.WATER_PL,
                dry_exchange_pl=dry_flow*run.WATER_PL,**at_end)


def main():
    refs = run.base.load()
    _,local,model,geo,_ = refs
    local.screen.params(model,geo,run.physical.ANGLE,.8)
    stream = local.screen.snapshots(geo,run.prior.SEED)
    checkpoint = run.HERE.parent/"2026-12-04-zygote-pocket-angle-screen"/"checkpoint_1314.npz"
    rows = []
    with np.load(checkpoint) as frozen:
        for k,item in enumerate(stream):
            if item["t"] not in (18.,24.):
                continue
            g = item["g"]
            normals = frozen[f"{k:03d}:outer_normals"]
            offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
            for step in run.sparse.STEPS:
                for load in run.LOADS:
                    for mode in ("dry-start","released-prefill","supported"):
                        rows.append(fixture(item,normals,offsets,step,load,mode,refs))
    (run.HERE/"opening_fixture.json").write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")
    for row in rows:
        if row["step"]==.25 and row["load"]==1.:
            print(row)


if __name__=="__main__":
    main()
