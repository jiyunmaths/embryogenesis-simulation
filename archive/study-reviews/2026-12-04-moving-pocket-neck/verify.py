"""Cross-check copied neck dynamics and summarize the moving-feedback comparison."""
import json

import numpy as np

from run import HERE, PRIOR, REG


def items(r,field):
    return dict(zip(r["addresses"],r[field]))


def analyze(r,fixed):
    trace = r["trace"]
    opens = [t for t in trace if t["opened"]]
    visible = [t for t in trace if t["area"]>0.]
    dt = r["coupling"]*.01
    gate = np.r_[False,[t["opened"] for t in trace],False].astype(int)
    transition = np.diff(gate)
    durations = np.flatnonzero(transition==-1)-np.flatnonzero(transition==1)
    dwell = float(max(0,int(durations.max())-1)*dt) if len(durations) else 0.
    a = r["local"][-1]
    b = fixed["local"][-1]
    after = None
    if opens:
        start = opens[-1]["t"]+3.
        f = {row["t"]:row for row in fixed["local"]}
        matching = [row for row in r["local"] if row["t"]>=start-1e-9]
        if matching:
            row = matching[0]
            after = dict(t=row["t"],tag=row["receiver_tag"],difference=row["receiver_water"]-f[row["t"]]["receiver_water"])
    passed = (not r["contact_failures"] and dwell>=.25-1e-9 and r["qualified_gross"]>=1e-5 and
              after is not None and after["tag"]>=1e-5 and after["difference"]>=1e-5)
    u,v = r["snapshots"][-1], fixed["snapshots"][-1]
    lab,ref = items(u,"labels"),items(v,"labels")
    inside_a,inside_b = items(u,"inner"),items(v,"inner")
    keep = {k for k in lab if inside_a[k] and inside_b[k]}
    families = r["families"]
    candidates = [s["share"] for s in r["snapshots"] if s["t"]>=31. and len(s["lead"])>=2]
    # A chosen free-lobe leader may differ from the owned-water leader only
    # by no more than the entire amount of reconstructed neck storage.
    water = {s["t"]:s["water"] for s in r["snapshots"]}
    bound = max((s["store"]/water[s["t"]] for s in r["local"] if water[s["t"]]>0.),default=0.)
    return dict(seed=r["seed"],case=r["case"],clock=r["coupling"],initial=r["first_edge"],
                dwell=dwell,first=opens[0]["t"] if opens else None,last=opens[-1]["t"] if opens else None,
                last_geometric=visible[-1]["t"] if visible else None,edge_events=r["edge_events"],
                failures=r["contact_failures"],transfer=r["total_net"],gross=r["total_gross"],
                qualified_gross=r["qualified_gross"],tag_generated=r["tag_generated"],tag_loss=r["tag_release"],
                retained_at_final=a["receiver_tag"],receiver_gain=a["receiver_water"]-b["receiver_water"],
                after=after,passes=bool(passed),cavity=r["cavity"],wet=u["wet"],pools=u["pools"],
                max_local_neck_mass_share=bound,max_multi_pool_share_tail=max(candidates,default=0.),
                largest_share=u["share"],water=u["water"],crossing=r["max_crossing"],
                final_axis=u["env_axis"],peak_axis=max(s["env_axis"] for s in r["snapshots"]),
                inside=u["inner_counts"],f_sd=u["f_log_sd"],same_labels=sum(lab[k]==ref[k] for k in lab),
                common_inner=len(keep),same_inner_labels=sum(lab[k]==ref[k] for k in keep),
                daughter_families=len(families),retaining_families=sum(f["continued"] for f in families),
                balance=max(r["water_salt_error"]+[r["max_ligand_error"],r["tag_budget"],r["partition_budget"]]))


def match_first_epoch(live):
    results = []
    for h in REG:
        for arm in ("fixed","mobile"):
            record = live[h,arm,.5]
            condition = "fixed" if arm=="fixed" else "press"
            archived = json.loads((PRIOR/"branches"/f"{h}-native-{condition}-0.005-256.json").read_text())
            frozen = next(c for c in archived["checkpoints"] if c["t"]==18.5)
            first = [t for t in record["trace"] if t["t"]<18.5-1e-12]
            np.testing.assert_allclose(len(first),100.)
            q_live = float(sum(t["through"]*.005 for t in first))
            diff = abs(q_live-frozen["net"])
            assert diff<2e-10
            results.append(dict(seed=h,arm=arm,transfer=q_live,error=diff))
    return results


def main():
    keys = [(h,case,dt) for h in REG for case in ("fixed","mobile") for dt in (.5,.25)]
    live = {k:json.loads((HERE/"branches"/f"{k[0]}-{k[1]}-{k[2]:g}.json").read_text()) for k in keys}
    early = match_first_epoch(live)
    results = [analyze(live[h,case,dt],live[h,"fixed",dt]) for h,case,dt in keys]
    assert all(x["balance"]<1e-8 for x in results)
    for x in results:
        print(x["seed"],x["case"],x["clock"],x["first"],x["last"],x["transfer"],
              x["retained_at_final"],x["passes"],x["cavity"],x["largest_share"])
    (HERE/"summary.json").write_text(json.dumps(dict(trajectories=results,first_epoch_reproduction=early,
                                                  max_balance=max(r["balance"] for r in results)),
                                                indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
