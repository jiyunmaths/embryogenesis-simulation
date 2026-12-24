"""Independently check film charges, frozen conductances and live cavity scores."""
import json

import numpy as np
from scipy.sparse import coo_matrix

import run


def check_charge():
    edges = np.array([[0,1],[1,2]])
    capacity = np.full(2,.08)
    before = np.zeros((2,2))
    original = np.array([[.1,.2],[0.,0.],[0.,0.]])
    fill, delta = run.charge(edges,capacity,before,np.zeros(2,dtype=int),original[:,0],original,.025)
    np.testing.assert_allclose(fill[:,0],[.05,.05],rtol=0.,atol=1e-15)
    np.testing.assert_allclose(delta.sum(axis=0),0.,rtol=0.,atol=1e-15)
    held = run.owners(edges,fill,3)
    np.testing.assert_allclose((original+delta-held)[:,0],0.,atol=1e-15,rtol=0.)
    np.testing.assert_allclose((original+delta-held).sum(axis=0)+fill.sum(axis=0),
                               original.sum(axis=0),atol=1e-15,rtol=0.)
    after_retirement = original+delta-run.owners(edges[1:],fill[1:],3)
    np.testing.assert_allclose((after_retirement-(original+delta-held)).sum(axis=0),fill[0],atol=1e-15)
    return dict(donor_water_bound=float(fill[:,0].sum()), water_salt_charged=fill.sum(axis=0).tolist(),
                store_released_on_retirement=fill[0].tolist())


def fixed():
    _,local,model,geo,_ = run.base.load()
    local.screen.params(model,geo,run.physical.ANGLE,.8)
    stream = local.screen.snapshots(geo,run.prior.SEED)
    checkpoint = run.SOURCE.parent/"2026-12-04-zygote-pocket-angle-screen"/"checkpoint_1314.npz"
    results = []
    with np.load(checkpoint) as frozen:
        for k,row in enumerate(stream):
            if row["t"] not in (18.,24.):
                continue
            g = row["g"]
            normals = frozen[f"{k:03d}:outer_normals"]
            offsets = g.outer_base[0]+g.xyz[0]@normals.T
            scale = run.physical.RADIUS/(np.cbrt(3.*g.dry_volume/(4.*np.pi))/geo.R0)
            length,width,margin = run.film.geometry(g,normals,offsets,run.GAP_UM/scale)
            safe = (margin>=run.base.MARGIN)&(width>0.)&(length>0.)
            inverse = np.divide(12.*run.physical.VISCOSITY*length*run.prior.WATER,
                                width*run.GAP_UM**3*run.prior.CLOCK,out=np.full(len(width),np.inf),where=safe)
            volume = row["fluid"][:,0]
            clear = g.clearance(g.radius(volume))
            wet = (volume>=geo.WET)&(clear>=run.base.MARGIN)
            for cap in run.CAPS:
                lead, chains = run.ranked_routes(g,g.edge,safe,inverse,volume,clear,geo.WET,cap)
                assert len({donor for donor,_ in chains})==len(chains)<=cap
                used = np.unique([i for _,chain in chains for i in chain]).astype(int)
                a,b = g.edge[used].T
                for _,chain in chains:
                    assert len(chain)>=2
                    by_pocket = np.bincount(g.edge[chain].ravel(),minlength=len(wet))
                    assert (~wet & (by_pocket==2)).any()
                one = coo_matrix((1./inverse[used],(a,b)),shape=(len(wet),)*2).tocsr()
                edge,diffusion = run.prior.routes.reduce_routes(one+one.T,np.flatnonzero(wet))
                p = np.zeros(len(wet))
                p[wet] = run.physical.cap(volume[wet])[2]
                a,b = edge.T
                q = diffusion*(p[a]-p[b])
                j = g.pairs.index(lead)
                rate = q[b==j].sum()-q[a==j].sum()
                results.append(dict(t=row["t"], cap=cap, routes=len(chains), strips=len(used),
                                     capacity_pl=float(np.sum(length[used]*width[used])*scale**2*run.GAP_UM/1000.),
                                     fixed_head_delivery_to31_pl=float(rate*(31.-row["t"])*run.WATER_PL)))
    return results


def score(x,start,end):
    rows = [r for r in x["tail"] if start<=r["t"]<=end]
    np.testing.assert_allclose([rows[0]["t"],rows[-1]["t"]],[start,end],rtol=0.,atol=1e-9)
    assert len(rows)==round((end-start)/x["hydraulic_dt"])+1
    winner = rows[-1]["label"]
    return (not x["max_crossing"] and not x["neck_failures"]
            and all(r["label"]==winner and r["share"]>=.8 and r["clearance"]>=run.base.MARGIN for r in rows),
            min(r["share"] for r in rows))


def check_branch(path):
    x = json.loads(path.read_text())
    dt,cap,paid = (x[k] for k in ("step","route_cap","paid"))
    end = x["final_bulk"]
    old = json.loads((run.SOURCE/"extended-branches"/f"{dt:g}-100.json").read_text())
    assert ([r for r in x["snapshots"] if r["t"]<=18.]==
            [r for r in old["snapshots"] if r["t"]<=18.])
    assert x["division"]==old["division"]
    assert len(x["choices"])==48
    np.testing.assert_allclose([r["t"] for r in x["choices"]],np.arange(18.,42.,.5),atol=1e-9,rtol=0.)
    assert x["peak_routes"]<=cap
    assert max(x["water_salt_error"])<1e-8 and max(x["exchange_error"])<1e-12
    assert x["remap_error"]<1e-12
    assert 0.<=x["via_dry_pl"]<=x["gross_flow_pl"]+1e-12
    assert max([x["final_stored_pl"],x["peak_stored_pl"]])<=x["peak_required_pl"]+1e-10
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],atol=1e-10,rtol=0.)
    if paid:
        assert x["charged_pl"]>0. and x["peak_stored_pl"]>0.
    else:
        assert x["charged_pl"]==x["released_pl"]==x["final_stored_pl"]==0.
    windows = [score(x,start,stop) for start,stop in ((31.,36.),(37.,42.))]
    peak = max(x["trace"]+x["tail"],key=lambda r:r["share"])
    late = [r for r in x["tail"] if r["t"]>=37.]
    last = x["tail"][-1]
    final_gate = windows[1][0]
    onset = None
    if final_gate:
        trace = [r for r in x["trace"] if r["t"]<31.]+x["tail"]
        last_failing = max((i for i,r in enumerate(trace)
                            if (r["label"]!=last["label"] or r["share"]<.8
                                or (r["clearance"] or 0.)<run.base.MARGIN)),default=-1)
        onset = trace[last_failing+1]["t"]
    return dict(step=dt,cap=cap,paid=paid,passes_31_36=windows[0][0],passes_37_42=final_gate,
                minimum_31_36=windows[0][1],minimum_37_42=windows[1][1],
                final_share=end["share"],final_bulk_pl=end["free"]*run.WATER_PL,
                final_water_pl=end["water"]*run.WATER_PL, final_wet=end["wet"],final_contact=end["label"],
                mean_live_routes=np.mean([r["routes"] for r in x["inventory_trace"]]),
                minimum_late_clearance=min((r["clearance"] for r in late if r["clearance"] is not None),default=None),
                peak_share=peak["share"],peak_time=peak["t"],sustained_onset=onset,
                **{k:x[k] for k in ("peak_filled","peak_routes","peak_stored_pl","peak_required_pl",
                                    "final_stored_pl","charged_pl","released_pl","gross_flow_pl","via_dry_pl",
                                    "net_to_final_pl","dry_flow_time","water_salt_error","exchange_error","reallocated_pl")},
                crossings=x["max_crossing"],native_failures=len(x["neck_failures"]))


if __name__=="__main__":
    fixtures = check_charge()
    frozen = fixed()
    print(json.dumps(dict(fixtures=fixtures,fixed=frozen),indent=2))
    paths = sorted((run.HERE/"branches").glob("*.json"))
    live = [check_branch(p) for p in paths]
    (run.HERE/"summary.json").write_text(json.dumps(dict(fixtures=fixtures,fixed=frozen,live=live),
                                                    indent=2,allow_nan=False)+"\n")
    for r in live:
        print(r["step"],r["cap"],r["paid"],r["final_share"],r["passes_37_42"],r["peak_stored_pl"])
