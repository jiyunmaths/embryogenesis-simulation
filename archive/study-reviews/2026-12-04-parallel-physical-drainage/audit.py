"""Check series/parallel resistance, shared donor limits and exact-prefix matching."""
import json
from types import SimpleNamespace

import numpy as np
from scipy.sparse import coo_matrix

from retaining_remap import RetainingRemap, distribute
from run import GAPS, HERE, STEPS, WATER, base, physical_exchange, routes


def fixtures():
    # Two series routes sharing the first two-node bottleneck.
    a, b = np.array([[0, 1], [1, 2], [2, 4], [1, 3], [3, 4]]).T
    mobility = np.array([2., 2., 2., 4., 4.])
    adjacency = coo_matrix((mobility, (a, b)), shape=(5, 5)).tocsr()
    edges, conductance = routes.reduce_routes(adjacency+adjacency.T, np.array([0, 4]))
    np.testing.assert_array_equal(edges, [[0, 4]])
    np.testing.assert_allclose(conductance, [1./(.5+1./3.)], rtol=1e-14)

    # A common donor feeding two receivers cannot spend the same water twice.
    edges = np.array([[0, 1], [0, 2]])
    volume = np.array([.01, .5, .4])
    fluid = np.column_stack((volume, .1*volume))
    native = np.zeros_like(fluid)
    native[0, 0] = -.005
    delta, flow, limit = physical_exchange(edges, np.ones(2), volume, fluid, native, .025, .005)
    np.testing.assert_allclose(flow.sum(), .005, rtol=1e-14)
    np.testing.assert_allclose(delta.sum(axis=0), 0., atol=1e-17)
    np.testing.assert_allclose(fluid[0, 0]+native[0, 0]+delta[0, 0], 0., atol=1e-17)
    assert limit<1.

    assigned, left = distribute(np.array([.1, .5]), np.ones(2), .5)
    np.testing.assert_allclose(assigned, [.1, .4], atol=1e-15)
    assert left==0.
    source = SimpleNamespace(pairs=[("a", "b")], xyz=np.zeros((1,3)))
    dest = SimpleNamespace(pairs=[("a", "c"), ("b", "d"), ("c", "d")],
                           xyz=np.array([[1.,0.,0.], [-1.,0.,0.], [0.,1.,0.]]),
                           outer_base=np.full((3,1), 2.), outer_slope=np.ones((3,1)),
                           areas=np.ones(3), dry_volume=1.)
    def missing(_, destination, values):
        return np.zeros((len(destination.pairs),2)), values.sum(axis=0)

    geometry = SimpleNamespace(CAP_COEFF=1., VUNIT_FRACTION=1., WET=.001)
    remap = RetainingRemap(missing, geometry, lambda: True, .01, lambda: 20.)
    deposited, lost = remap(source, dest, np.array([[.8,.6]]))
    np.testing.assert_allclose(deposited, [[.4,.3], [.4,.3], [0.,0.]], atol=1e-15)
    np.testing.assert_array_equal(lost, [0.,0.])
    assert remap.events[0]["recipients"]==2

    frozen = json.loads((HERE/"fixed.json").read_text())
    for t in (18., 24.):
        rows = [r for r in frozen if r["t"]==t]
        for other in rows[1:]:
            factor = other["gap_nm"]/rows[0]["gap_nm"]
            np.testing.assert_allclose(other["to_leader_by31_pl"]/rows[0]["to_leader_by31_pl"],
                                       factor**3, rtol=1e-10)
            np.testing.assert_allclose(other["inventory_pl"]/rows[0]["inventory_pl"], factor, rtol=1e-10)
    return dict(shared_bottleneck_conductance=float(conductance[0]), limited_total_donor_transfer=float(flow.sum()), conserved_remap_water=float(deposited[:,0].sum()),
                fixed_network_max_full_solve_error=max(r["max_flux_check_error"] for r in frozen))


def prefix_rows(result):
    return [row for row in result["snapshots"] if row["t"]<=18.]


def check_branches(retained=False):
    values = []
    prefix = "retained-" if retained else ""
    for step in STEPS:
        def read(gap):
            return json.loads((HERE/(prefix+"branches")/f"{step:g}-{gap:g}.json").read_text())

        control = read(0.)
        archived = HERE.parent/"2026-12-04-early-pocket-necks"/"branches"/f"1314-first_wet-{step:g}.json"
        historical = json.loads(archived.read_text())
        if not retained:
            assert control["snapshots"]==historical["snapshots"]

        alternatives = [(gap, False, read(gap)) for gap in GAPS]
        wet_only = HERE/(prefix+"wet-only")/f"{step:g}-100.json"
        if wet_only.exists():
            alternatives.append((100., True, json.loads(wet_only.read_text())))
        for gap, wet_control, x in alternatives:
            # The new paths are introduced after the t=18 observation.
            assert x["division"]==control["division"]
            assert prefix_rows(x)==prefix_rows(control)
            assert len(x["individual_tail"]) == round(5./x["hydraulic_dt"])+1
            tail = x["individual_tail"]
            f = x["final_bulk"]
            np.testing.assert_allclose([tail[0]["t"],tail[-1]["t"]], [31.,36.], rtol=0.,atol=1e-9)
            qualifies = (not x["max_crossing"] and not x["neck_failures"]
                         and min(r["share"] for r in tail)>=.8
                         and all(r["clearance"] is not None and r["clearance"]>=base.MARGIN for r in tail)
                         and all(r["label"]==f["label"] for r in tail))
            assert x["individual_persistent_cavity"]==qualifies
            assert abs(f["water"]-x["snapshots"][-1]["water"])<1e-12
            assert 0.<=x["supported_dry"]<=x["supported_gross"]+1e-12
            if gap==0.:
                assert x["supported_gross"]==0.
            if wet_control:
                assert x["wet_only"] and x["supported_dry"]==0.
            assert max(x["water_salt_error"])<1e-8
            assert max(x["micro_water_salt_exchange_error"])<1e-12
            if retained:
                assert x["retaining_remap"]
                np.testing.assert_allclose(x["remap_loss"], control["remap_loss"], rtol=0., atol=1e-12)
                assert x["retention_error"]<1e-12
                original = json.loads((HERE/("wet-only" if wet_control else "branches")/
                                       f"{step:g}-{gap:g}.json").read_text())
                assert prefix_rows(original)==prefix_rows(x)
            values.append(dict(dt=step, gap_nm=gap, wet_only=wet_control, **f, min_tail_share=x["individual_tail_min"],
                               max_tail_share=max(r["share"] for r in x["individual_tail"]),
                               peak_share=max(r["share"] for r in x["individual_trace"]),
                               minimum_tail_clearance=min((r["clearance"] for r in x["individual_tail"]
                                                           if r["clearance"] is not None), default=None),
                               tail_label_count=len({tuple(r["label"] or []) for r in x["individual_tail"]}),
                               persistent=x["individual_persistent_cavity"],
                               persistent_native_merger=x["persistent_cavity"], native_failures=len(x["neck_failures"]),
                               crossings=x["max_crossing"], supported_gross_pl=x["supported_gross"]*WATER/1000.,
                               via_dry_pl=x["supported_dry"]*WATER/1000.,
                               net_to_final_contact_pl=x["net_to_final_contact"]*WATER/1000.,
                               max_strips=x["peak_supported_edges"], max_terminal_links=x["peak_reduced_pairs"],
                               max_inventory_pl=x["peak_inventory_pl"], limiter=x["min_film_limiter"],
                               final_bulk_pl=f["free"]*WATER/1000., total_water_pl=f["water"]*WATER/1000.,
                               remap_water_loss_pl=x["remap_loss"][0]*WATER/1000.,
                               reassigned_water_pl=x.get("retained_on_contact_loss",[0.])[0]*WATER/1000.,
                               largest_reassignment_pl=max((z["water"]*WATER/1000. for z in x.get("contact_loss_events",[])),default=0.),
                               min_water_during_screen_pl=min(r["water"] for r in tail)*WATER/1000.,
                               nonlocal_reassignment_pl=x.get("retained_nonlocal_water",0.)*WATER/1000.,
                               wet_threshold_time=next((r["t"] for r in x["individual_trace"] if r["share"]>=.8), None),
                               water_salt_error=x["water_salt_error"],
                               micro_exchange_error=x["micro_water_salt_exchange_error"]))
    return values


def check_extension():
    values = []
    for step in STEPS:
        for wet_only, folder in ((False,"branches"),(True,"wet-only")):
            name = f"{step:g}-100.json"
            old = json.loads((HERE/("retained-"+folder)/name).read_text())
            extended = json.loads((HERE/("extended-"+folder)/name).read_text())
            end = extended["final_bulk"]
            prefix = [row for row in extended["snapshots"] if row["t"]<=36.]
            assert prefix==old["snapshots"]
            assert extended["division"]==old["division"]
            assert extended["retaining_remap"] and extended["wet_only"]==wet_only
            tail = extended["individual_tail"]
            dt = extended["hydraulic_dt"]
            np.testing.assert_allclose([tail[0]["t"],tail[-1]["t"]], [37.,42.], rtol=0.,atol=1e-9)
            assert len(tail)==round(5./dt)+1

            def passes(r):
                return (r["share"]>=.8 and r["label"]==end["label"] and r["clearance"] is not None
                        and r["clearance"]>=base.MARGIN)

            acceptable = not extended["max_crossing"] and not extended["neck_failures"]
            gate = acceptable and all(map(passes,tail))
            assert gate==extended["individual_persistent_cavity"]
            onset = None
            if gate:
                trace = [r for r in extended["individual_trace"] if r["t"]<31.]+extended["individual_from31"]
                index = max((i for i,r in enumerate(trace) if not passes(r)),default=-1)
                onset = trace[index+1]["t"]
            assert max(extended["water_salt_error"])<1e-8 and extended["retention_error"]<1e-12
            np.testing.assert_allclose(extended["remap_loss"], old["remap_loss"], rtol=0.,atol=1e-12)
            if wet_only:
                assert extended["supported_dry"]==0.
            values.append(dict(dt=step, wet_only=wet_only, label=end["label"], wet=end["wet"],
                               end_share=end["share"], min_tail_share=min(r["share"] for r in tail),
                               min_tail_clearance=min((r["clearance"] for r in tail if r["clearance"] is not None),
                                                      default=None),
                               final_bulk_pl=end["free"]*WATER/1000., water_pl=end["water"]*WATER/1000.,
                               crossings=extended["max_crossing"], native_failures=len(extended["neck_failures"]),
                               flow_through_dry_pl=extended["supported_dry"]*WATER/1000.,
                               onset=onset, persistent=gate, water_salt_error=extended["water_salt_error"]))
    return values


if __name__=="__main__":
    fixture_results = fixtures()
    original_complete = (len(list((HERE/"branches").glob("*.json")))==8
                         and len(list((HERE/"wet-only").glob("*.json")))==2)
    retained_complete = (len(list((HERE/"retained-branches").glob("*.json")))==8
                         and len(list((HERE/"retained-wet-only").glob("*.json")))==2)
    if original_complete:
        payload = dict(fixtures=fixture_results, archived_remap=check_branches())
        if retained_complete:
            payload["retained_remap"] = check_branches(retained=True)
        extension_complete = all((HERE/folder/f"{step:g}-100.json").exists()
                                 for folder in ("extended-branches","extended-wet-only") for step in STEPS)
        if extension_complete:
            payload["extension"] = check_extension()
        (HERE/"summary.json").write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n")
    print(json.dumps(fixture_results, indent=2))
