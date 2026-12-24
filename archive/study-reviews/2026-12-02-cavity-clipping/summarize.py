"""Summarize the saved clipping controls; independently check the per-trajectory decisions."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
DEFAULT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-clipping-control-v1")


def span(values):
    values = [float(v) for v in values if v is not None]
    return [min(values),max(values)] if values else None


def group_stats(group, observed):
    tested = [r for r in group if r["migration_passed"] is not None]
    passing = [r for r in tested if r["migration_passed"]]
    return dict(total=len(group),evaluable=len(tested),passed=len(passing),
                qualifying_shift_range=span(r["shift"] for r in tested),
                any_measurable_shift_range=span(r["shift"] for r in group),
                as_large_as_observed=sum(r["shift"]<=observed[r["embryo"]] for r in tested),
                passed_as_large_as_observed=sum(r["shift"]<=observed[r["embryo"]] for r in passing),
                paired_endpoint_bias_range=span(r["paired_bias"] for r in group),
                n_paired_endpoints=sum(r["paired_bias"] is not None for r in group))


def audit_score(frames,score):
    rows = sorted(frames,key=lambda r:r["burst"])
    first = next((r for r in rows if r["vol"]>=1000 and r["ecc"] is not None),None)
    peak = max(rows,key=lambda r:r["vol"])
    large = sum(r["vol"]>=2000 for r in rows)
    change = None if first is None or peak["ecc"] is None else peak["ecc"]-first["ecc"]
    pass_test = None if change is None or large<3 or peak["vol"]<15000 else (
        change<=-.10 and .15<=peak["ecc"]<=.55)
    if (pass_test,change,large)!=(score["migration_passed"],score["shift"],score["n_ge_2k"]):
        raise AssertionError("Per-frame data disagree with the saved score")


def main(study):
    saved = json.loads((study/"summary.json").read_text())
    frames = json.loads((study/"synthetic_frames.json").read_text())
    real = json.loads((study/"september_frames.json").read_text())
    runs = saved["synthetic"]
    observed = {e:p["shift"] for e,p in saved["profiles"].items()}
    by_key = {(r["embryo"],r["arm"],r["cosine"],r["policy"]):r for r in runs}
    false_passes = []
    for key,trajectory in by_key.items():
        e,arm,c,policy = key
        rows = {f["burst"]:f for f in frames if (f["embryo"],f["arm"],f["cosine"],f["policy"])==key}
        audit_score(rows.values(),trajectory)
        original = by_key[(e,arm,c,"uncropped")]
        endpoints = [original["onset"]["burst"],original["peak"]["burst"]]
        first,peak = (rows[b]["ecc"] for b in endpoints)
        trajectory["paired_bias"] = (peak-first-original["shift"]) if first is not None and peak is not None else None
        if arm=="stationary" and trajectory["migration_passed"]:
            false_passes.append(dict(embryo=e,cosine=c,policy=policy,shift=trajectory["shift"],
                                     area_matched=trajectory["matched"],peak_ecc=trajectory["peak"]["eccentricity"]))
    summary = {}
    for policy in ("uncropped","shared_cut","individual_cut"):
        summary[policy] = {}
        for arm in ("stationary","moving"):
            selected = [r for r in runs if r["policy"]==policy and r["arm"]==arm]
            summary[policy][arm] = dict(all=group_stats(selected,observed),
                                        area_matched=group_stats([r for r in selected if r["matched"]],observed),
                                        by_embryo={e:group_stats([r for r in selected if r["embryo"]==e and r["matched"]],observed)
                                                   for e in observed})
    if any(r["max_scaled_radius"]>=1.0 for r in frames):
        raise ValueError("Phantom containment failure")
    original = {r["burst"]:r for r in real if r["policy"]=="uncropped"}
    empirical = {}
    for e in observed:
        empirical[e] = {}
        for mode in ("uncropped","schedule","onset","peak"):
            policy = "uncropped" if mode=="uncropped" else e+"_"+mode
            sr = saved["september"][mode][e]
            rows = [r for r in real if r["policy"]==policy]
            audit_score(rows,sr)
            detected = [r for r in rows if original[r["burst"]]["ecc"] is not None]
            common = [r for r in detected if r["ecc"] is not None]
            base = saved["september"]["uncropped"][e]
            both = [next(r["ecc"] for r in rows if r["burst"]==base[k]["burst"]) for k in ("onset","peak")]
            empirical[e][mode] = dict(reference_detected=len(detected),retained=len(common),
                                      area_matched=sum(r["matched"] for r in rows),
                                      matched_reference_detections=sum(r["matched"] for r in detected),
                                      newly_detected=sum(r["ecc"] is not None and original[r["burst"]]["ecc"] is None for r in rows),
                                      bias_range=span(r["ecc"]-original[r["burst"]]["ecc"] for r in common),
                                      shift=sr["shift"],max_um3=sr["peak"]["um3"],
                                      original_endpoint_change=both[1]-both[0] if None not in both else None)
    out = dict(source=str(study),hashes=saved["hashes"],synthetic=summary,false_positives=false_passes,
               known_shift=span(r["true_shift"] for r in runs if r["arm"]=="moving"),
               max_scaled_radius=max(r["max_scaled_radius"] for r in frames),
               september=empirical)
    phase_dir = study/"axial_phase"
    if (phase_dir/"summary.json").exists():
        phase = json.loads((phase_dir/"summary.json").read_text())
        phase_frames = json.loads((phase_dir/"frames.json").read_text())
        phase_runs = phase["runs"]
        index = {(r["embryo"],r["arm"],r["cosine"],r["policy"]):r for r in phase_runs}
        for key,score in index.items():
            e,arm,c,policy = key
            g = {r["burst"]:r for r in phase_frames if (r["embryo"],r["arm"],r["cosine"],r["policy"])==key}
            audit_score(g.values(),score)
            ref = index[(e,arm,c,"phase_reference")]
            f,p = (g[ref[k]["burst"]]["ecc"] for k in ("onset","peak"))
            score["paired_bias"] = (p-f-ref["shift"]) if p is not None and f is not None else None
            if policy=="phase_reference" and any(not r["full"] for r in g.values()):
                raise ValueError("Phase-specific reference is clipped")
        out["axial_phase"] = {}
        for policy in ("phase_reference","phase_shared_cut"):
            out["axial_phase"][policy] = {}
            for arm in ("stationary","moving"):
                selected=[r for r in phase_runs if r["policy"]==policy and r["arm"]==arm]
                out["axial_phase"][policy][arm]=dict(all=group_stats(selected,observed),
                    area_matched=group_stats([r for r in selected if r["matched"]],observed),
                    by_embryo={e:group_stats([r for r in selected if r["embryo"]==e and r["matched"]],observed)
                               for e in observed})
    (HERE/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")

    # Display positive and negative controls using identical scales and explicit coverage.
    fig, axes = plt.subplots(1,2,figsize=(10,4.7),sharey=True)
    colors = ["#246397","#a35420","#298166"]
    for ax,arm in zip(axes,("stationary","moving")):
        ax.axhline(0,color="0.45",lw=.8)
        ax.axhline(-.1,color="0.4",ls="--",lw=1)
        for i,(emb,color) in enumerate(zip(observed,colors)):
            q = sorted((r for r in runs if r["policy"]=="shared_cut" and r["arm"]==arm and r["embryo"]==emb),
                       key=lambda r:r["cosine"])
            offset=(i-1)*.037
            for r in q:
                x=r["cosine"]+offset
                if r["migration_passed"] is None:
                    ax.plot(x,.034,marker="x",ms=5,transform=ax.get_xaxis_transform(),color=color)
                else:
                    ax.plot(x,r["shift"],marker="o",ms=5,markerfacecolor=color if r["matched"] else "white",
                            markeredgecolor=color)
            ax.plot([],[],color=color,marker="o",ls="",label=emb[-2:])
        ax.plot([r["cosine"] for r in q],[r["true_shift"] for r in q],color="black",lw=1.4,label="True shift")
        ax.set(xticks=[-1,-.5,0,.5,1],xlabel="Cavity orientation (axial direction cosine)",
               title="Stationary cavity" if arm=="stationary" else "Known inward movement")
        ax.grid(axis="y",alpha=.18)
    axes[0].set_ylabel("Measured peak minus onset eccentricity")
    axes[0].legend(ncol=2,fontsize=8)
    fig.text(.5,.02,"Filled = area matched    Open = outside area tolerance    × at base = unevaluable    Dashed line = required decrease",
             ha="center",fontsize=9)
    fig.tight_layout(rect=(0,.08,1,1))
    fig.savefig(HERE/"clipping_controls.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study",type=Path,default=DEFAULT)
    main(p.parse_args().study)
