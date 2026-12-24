"""Summarize saved histograms, paired outcomes, and whole-loop refinement."""
from collections import Counter
import json

import numpy as np
from scipy.integrate import quad
from scipy.spatial import ConvexHull, HalfspaceIntersection

from run import HERE, SEEDS, COARSE, FINE
from geometry import Contacts, CAP_HEIGHT, CAP_COEFF, N0
from benchmarks.blastocyst_moving_lumen_icm import polyhedron_moments


def slit_quadrature_check():
    prior = HERE.parent / "2026-12-04-zygote-cavity-merger"
    row = next(s for s in json.loads((prior/"merger_audit.json").read_text())
               if s["dt"]==.02 and s["phase"]=="aperture")
    with np.load(prior/"geometry_1311.npz") as data:
        k, = np.flatnonzero((data["i"]==54)&(data["j"]==167))
        length = data["length"][k:k+1]
        z = np.array([[data["p"][k], data["q"][k]]])
        d = np.array([[data["d"][k], data["e"][k]]])
        v_hull = float(data["hull_volume"])
    dummy = np.zeros((2,3))
    g = Contacts(np.zeros((2,2),dtype=int), [], dummy, dummy, np.ones(2), np.zeros(2,dtype=bool),
                 np.array([[0,1]]), length, z, d, dummy, dummy, v_hull)
    v = np.array(row["volume_percent"])
    width, aperture, rate = [a[0] for a in g.apertures(v)]
    rad = np.cbrt(v*.01*v_hull/CAP_COEFF)
    reach = np.sqrt(rad**2-d[0]**2)
    a = max(0., max(z[0]-reach))
    b = min(length[0], min(z[0]+reach))
    sphere = rad*(1+CAP_HEIGHT**2)/(2*CAP_HEIGHT)

    def h(x):
        return 2*np.maximum(0., np.sqrt(sphere**2-(x-z[0])**2-d[0]**2)-sphere+CAP_HEIGHT*rad)

    exact_area = quad(lambda x: min(h(x)), a,b, epsabs=1e-14)[0]

    def mobility(x):
        h1,h2 = h(x)**3
        return 8e6*h1*h2/(h1+h2)

    exact_rate = quad(mobility,a,b,epsabs=1e-14)[0]
    diffs = [abs(aperture/exact_area-1), abs(rate/exact_rate-1)]
    assert abs(width-(b-a))<1e-12 and max(diffs)<.03
    return dict(width=width, area=aperture, mobility=rate, relative_area_error=diffs[0], relative_mobility_error=diffs[1])


def stem(seed, arm, clock):
    return f"{seed}-{arm}-{clock:g}"


def read(seed, arm, clock):
    path = HERE/"branches"/f"{stem(seed,arm,clock)}.json"
    return json.loads(path.read_text())


def map_field(row, key):
    return dict(zip(row["addresses"], row[key]))


def summarize(row):
    snapshots = row["snapshots"]
    final = snapshots[-1]
    common_inner = set(a for a, inside in map_field(final, "inner").items() if inside)
    tail = [s for s in snapshots if s["t"] >= final["t"]-5.]
    stable = Counter()
    for a in common_inner:
        label = map_field(final, "labels")[a]
        if label and all(map_field(s,"inner").get(a,False) and map_field(s,"labels").get(a)==label for s in tail):
            stable[label] += 1
    cent = final["pocket_centroid"]
    shift_axis = max(s["env_axis"] for s in snapshots)
    midpoint = [s for s in snapshots if s["t"]>=7.5]
    family = row["families"]
    alt_pocket = [s["share"] for s in snapshots if s["wet"]>=2]
    return dict(seed=row["seed"], arm=row["arm"], dt=row["dt"], final_cells=final["n"],
                first_open=row["first_open"], first_wet=row["first_wet"],
                first_inner_split=next((s["t"] for s in snapshots if min(s["inner_counts"][:2])>0), None),
                first_seal=next((s["t"] for s in snapshots if s["seal"]>=.65), None),
                f_log_sd=final["f_log_sd"], f_bias=final["f_bias"], counts=final["counts"], inner=final["inner_counts"],
                inner_wide=final["inner_counts_wide"], founders=final["founders"],
                stable_inner=[stable[1],stable[-1]], eligible_mothers=len(family),
                strict_retention=sum(f["continued"] for f in family), endpoint_retention=sum(f["final_match"] for f in family),
                env_axis_final=final["env_axis"], env_axis_peak=shift_axis,
                pocket_axis=final["pocket_axis"], pocket_centroid=cent,
                eccentricity=float(np.linalg.norm(cent)) if cent is not None else None,
                water=final["water"], wet=final["wet"], wet_peak=max(s["wet"] for s in snapshots),
                fluid_pools=final["pools"], lead_share=final["share"], peak_shared_multi=max(alt_pocket,default=0.),
                true_edges=sum(len(s["new_wet_pairs"]) for s in snapshots),
                max_apertures=max(s["apertures"] for s in snapshots), peak_crossing=row["max_crossing"],
                clearance=final["lead_clearance"], cavity=row["cavity"], elapsed=row["elapsed"],
                max_identity_tension_spread=max(s["marker_tension_spread"] for s in midpoint),
                max_water_salt_error=row["water_salt_error"], ligand_error=row["max_ligand_error"],
                vol_error=row["envelope_vol_error"], reciprocity=row["reciprocity"], remap_loss=row["remap_loss"],
                min_limiter=row["limiter"])


def compare(a, b):
    a, b = a["snapshots"][-1], b["snapshots"][-1]
    first, second = map_field(a, "labels"), map_field(b, "labels")
    inner_a, inner_b = map_field(a,"inner"), map_field(b,"inner")
    assert first.keys() == second.keys()
    inner = {k for k in first if inner_a[k] and inner_b[k]}
    ca, cb = map_field(a,"state"), map_field(b,"state")
    da = np.array([ca[k] for k in sorted(ca)])
    db = np.array([cb[k] for k in sorted(cb)])
    shift = (float(np.linalg.norm(np.array(a["pocket_centroid"])-b["pocket_centroid"]))
             if a["pocket_centroid"] is not None and b["pocket_centroid"] is not None else None)
    return dict(label_diffs=sum(first[k]!=second[k] for k in first), common_inner=len(inner),
                common_inner_diffs=sum(first[k]!=second[k] for k in inner),
                inner_membership_diffs=sum(inner_a[k]!=inner_b[k] for k in first),
                rms_F=float(np.sqrt(np.mean((da[:,2]-db[:,2])**2))), env_axis_diff=a["env_axis"]-b["env_axis"],
                cavity_shift=shift,
                water_diff=a["water"]-b["water"], graph_count_diff=a["graph_contacts"]-b["graph_contacts"])


def main():
    rows, comparisons = [], {}
    vertices = HalfspaceIntersection(np.column_stack((N0,-np.ones(len(N0)))), np.zeros(3)).intersections
    shape_error = 0.
    for seed in SEEDS:
        nominal = read(seed,"full",COARSE)
        arms = ["full","no_cue","identity_cut","pump_off","signal_geometry_cut","dry_scaffold"]
        if seed==SEEDS[0]:
            arms += ["reverse_cue","fast_slit"]
        assert nominal["snapshots"][0]["n"]==1 and nominal["snapshots"][-1]["n"]==64
        for arm,dt in [(arm,COARSE) for arm in arms]+[("full",FINE)]:
            state = read(seed,arm,dt)
            assert state["division"] == nominal["division"]
            result = summarize(state)
            assert result["final_cells"] == 64
            assert result["ligand_error"]<1e-7 and max(result["max_water_salt_error"])<1e-8
            assert result["vol_error"]<1e-8 and result["reciprocity"]<1e-10
            if arm == "pump_off":
                assert result["water"]<1e-11 and result["wet"]==0
            if arm == "identity_cut":
                assert result["max_identity_tension_spread"] == 0.
            if arm != "dry_scaffold":
                with np.load(HERE/"branches"/f"{stem(seed,arm,dt)}.npz") as geometry:
                    shell = vertices @ geometry["affine"]
                    _, _, covariance = polyhedron_moments(shell, ConvexHull(shell).simplices)
                    eig = np.linalg.eigvalsh(covariance)
                    shape_error = max(shape_error, abs(np.sqrt(eig[-1]/eig[0])-result["env_axis_final"]))
            if arm!="full" or dt!=COARSE:
                comparisons[stem(seed,arm,dt)] = compare(nominal,state)
            rows.append(result)
    assert len(rows)==16
    maxes = {k: max(r[k] for r in rows) for k in ("ligand_error","vol_error","reciprocity")}
    maxes["water_salt"] = max(max(r["max_water_salt_error"]) for r in rows)
    assert shape_error < 1e-10
    (HERE/"summary.json").write_text(json.dumps(dict(runs=rows, differences=comparisons, budgets=maxes,
                                                   shape_reconstruction_error=shape_error,
                                                   slit_audit=slit_quadrature_check()),
                                              indent=2,allow_nan=False)+"\n")
    for r in rows:
        print(r["seed"],r["arm"],r["dt"],r["inner"],r["stable_inner"],r["first_wet"],r["pools"] if "pools" in r else r["fluid_pools"],
              r["water"],r["lead_share"],r["cavity"],r["env_axis_peak"],r["elapsed"])


if __name__=="__main__":
    main()
