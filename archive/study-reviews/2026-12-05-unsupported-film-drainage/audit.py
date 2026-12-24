"""Check pressure balance, gap dynamics, water accounting and cavity persistence."""
import json

import numpy as np
from scipy.integrate import solve_ivp

import run


def check_gap():
    def trajectory(h,p,load,k,length,total,step):
        gap = np.array([h])
        for _ in range(round(total/step)):
            gap = run.advance_gap(gap,p,load,np.array([k]),length,step)
        return gap[0]

    comparisons = []
    for name,h,p,load,k,length,total in (
            ("wet opening",.005,175.,100.,1300.,12.,.12),
            ("squeeze closure",.100,130.,155.,1300.,12.,.12),
            ("elastic plateau",.10,168.,100.,1300.,12.,.12)):
        exact = solve_ivp(lambda t,x: run.prior.CLOCK*x**3*(p-load-k*x)/(3.*run.physical.VISCOSITY*length**2),
                          (0.,total),[h],method="Radau",rtol=5e-11,atol=5e-13).y[0,-1]
        x = [trajectory(h,p,load,k,length,total,s) for s in (.005,.0025)]
        coarse_error, fine_error = abs(x[0]-exact),abs(x[1]-exact)
        assert coarse_error<.00025
        assert fine_error<=coarse_error+1e-10
        assert (x[1]>h)==(p-load-k*h>0.)
        comparisons.append(dict(mode=name,reference_gap_nm=1000.*exact,coarse_gap_nm=1000.*x[0],
                                refined_gap_nm=1000.*x[1]))
    edges = np.array([[0,1],[1,2],[3,4]])
    mobility = np.array([2.,1.,3.])
    terminal = np.array([True,False,True,False,False])
    p,source,adj = run.liquid_network(5,edges,mobility,terminal,np.array([160.,0.,100.,0.,0.]))
    np.testing.assert_allclose(p,[160.,140.,100.,0.,0.],rtol=0.,atol=1e-12)
    np.testing.assert_array_equal(source,[0,0,2,-1,-1])
    edges,mobility = run.prior.routes.reduce_routes(adj,np.flatnonzero(terminal))
    np.testing.assert_array_equal(edges,[[0,2]])
    np.testing.assert_allclose(mobility,[2./3.],rtol=1e-14)
    return dict(gap_comparisons=comparisons,dry_junction_pressure_pa=float(p[1]),
                series_conductance=float(mobility[0]))


def read_window(x,start,stop):
    rows = [r for r in x["tail"] if start<=r["t"]<=stop]
    np.testing.assert_allclose([rows[0]["t"],rows[-1]["t"]],[start,stop],atol=1e-9,rtol=0.)
    assert len(rows)==round((stop-start)/x["hydraulic_dt"])+1
    end = rows[-1]["label"]
    passes = (not x["max_crossing"] and not x["neck_failures"]
              and all(r["share"]>=.8 and r["label"]==end and r["clearance"]>=run.base.MARGIN for r in rows))
    return passes,min(r["share"] for r in rows)


def branch(path):
    x = json.loads(path.read_text())
    step = x["step"]
    paid = json.loads((run.SOURCE.parent/"branches"/f"{step:g}-8-paid.json").read_text())
    assert x["division"]==paid["division"]
    assert [r for r in x["snapshots"] if r["t"]<=18.]==[r for r in paid["snapshots"] if r["t"]<=18.]
    assert max(x["water_salt_error"])<1e-8
    assert max(x["exchange_error"])<1e-12 and x["remap_error"]<1e-12
    assert 0.<=x["via_dry_pl"]<=x["gross_flow_pl"]+1e-12
    np.testing.assert_allclose(x["charged_pl"]-x["released_pl"],x["final_stored_pl"],rtol=0.,atol=1e-10)
    if x["load_factor"] is None:
        assert all(x[key]==0. for key in ("peak_filled","peak_gap_nm","charged_pl","open_time","via_dry_pl"))
    else:
        np.testing.assert_allclose([r["t"] for r in x["choices"]],np.arange(18.,42.,.5),atol=1e-9,rtol=0.)
        assert max((r["paths"] for r in x["choices"]),default=0)<=8
    passage = []
    trace = x["inventory_trace"]
    for a,b in zip(trace[:-1],trace[1:],strict=True):
        if b["dry_transfer_pl"]-a["dry_transfer_pl"]>1e-7:
            passage.append((a["t"],b["t"]))
    windows = [read_window(x,a,b) for a,b in ((31.,36.),(37.,42.))]
    end = x["final_bulk"]
    peak = max(x["trace"]+x["tail"],key=lambda r:r["share"])
    return dict(step=step,load_factor=x["load_factor"],passes_31_36=windows[0][0],passes_37_42=windows[1][0],
                minimum_31_36=windows[0][1],minimum_37_42=windows[1][1],final_share=end["share"],
                final_bulk_pl=end["free"]*run.WATER_PL,final_water_pl=end["water"]*run.WATER_PL,
                final_contact=end["label"],final_wet=end["wet"],peak_share=peak["share"],peak_share_time=peak["t"],
                dry_passage_sample_windows=passage,crossings=x["max_crossing"],native_failures=len(x["neck_failures"]),
                **{key:x[key] for key in ("peak_filled","peak_gap_nm","peak_aspect","peak_transit_gap_nm",
                                          "peak_complete_routes","open_time","peak_stored_pl","final_stored_pl",
                                          "charged_pl","released_pl","gross_flow_pl","via_dry_pl","dry_flow_time",
                                          "net_to_final_pl","exchange_error","reallocated_pl","water_salt_error")})


if __name__=="__main__":
    fixtures = check_gap()
    live = [branch(p) for p in sorted((run.HERE/"branches").glob("*.json"))]
    (run.HERE/"summary.json").write_text(json.dumps(dict(fixtures=fixtures,live=live),indent=2,allow_nan=False)+"\n")
    print(json.dumps(fixtures,indent=2))
    for r in live:
        print(r["step"],r["load_factor"],r["final_share"],r["minimum_37_42"],r["passes_37_42"],
              r["peak_gap_nm"],r["via_dry_pl"])
