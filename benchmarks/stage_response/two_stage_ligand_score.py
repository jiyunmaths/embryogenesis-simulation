"""Recount same-cell maintenance across the step and compare matched counterfactuals."""
import numpy as np

from benchmarks.stage_response import two_stage_ligand as B

A,M,T,D,S,W=B.A,B.M,B.T,B.D,B.S,B.W
LABELS=("NANOG","GATA6")


def membership(classes):
    return np.stack([classes==i for i in (0,1)],axis=-1)


def inspect(early,tail):
    status=membership(np.concatenate((early,tail[1:]),axis=0))
    eligible=status[0].copy()
    loss=np.full((len(T.INDEX),2),-1)
    for h,observed in enumerate(status):
        eligible &= observed
        loss[(loss<0)&(eligible.sum(axis=1)<2)]=h
    post=membership(tail).all(axis=0)
    np.testing.assert_array_equal(eligible,membership(early).all(axis=0)&post)
    assert ((loss<0)|(loss>B.SWITCH)).all()
    ok=eligible.sum(axis=1)>=2
    np.testing.assert_array_equal(ok,loss<0)
    endpoint=((status[0]&status[-1]).sum(axis=1)>=2).all(axis=-1)
    reset=(post.sum(axis=1)>=2).all(axis=-1)
    assert (ok.all(axis=-1)<=endpoint).all() and (ok.all(axis=-1)<=reset).all()
    return ok,eligible,loss,endpoint,reset


def paired(treatment,control):
    return dict(gained=W.HISTORIES[treatment&~control].tolist(),lost=W.HISTORIES[control&~treatment].tolist(),
                both_pass=int((treatment&control).sum()),both_fail=int((~treatment&~control).sum()))


def describe(grid,flags):
    joint=flags.all(axis=-1)
    out={}
    for label,indices in (("all",np.arange(len(grid))),("down",np.flatnonzero(grid<B.FIRST)),
                          ("up",np.flatnonzero(grid>B.FIRST))):
        counts=joint[indices].sum(axis=1)
        best=int(counts.max())
        out[label]=dict(best=best,best_doses=(grid[indices[counts==best]]/B.SCALE).tolist(),
                        any_success=int(joint[indices].any(axis=0).sum()))
    out["never"]=W.HISTORIES[~joint.any(axis=0)].tolist()
    for i,k in enumerate(LABELS):
        out[k+"_all48"]=(grid[flags[...,i].all(axis=1)]/B.SCALE).tolist()
        out[k+"_never"]=W.HISTORIES[~flags[...,i].any(axis=0)].tolist()
    return out


def run():
    B.verify()
    manifest=S.read(B.OUT/"runs.json")
    assert manifest["pin"]==S.sha(B.PIN)
    records=manifest["cases"]
    assert manifest["extra"]==B.refinement(records)==S.read(B.OUT/"refinement.json")["extra"]
    grid=np.array(sorted(set(B.GRID)|set(manifest["extra"])))
    flags=np.empty((2,len(grid),len(T.INDEX),2),bool)
    rows,histories,checks=[],[],[]
    for j,v in enumerate(grid):
        ends=[]
        for lv,level in enumerate(T.R.LEVELS):
            ref,release,old,tagged=B.parent(lv)
            name=B.key(v,lv)
            path=B.OUT/f"{name}.npz"
            assert S.sha(path)==records[name]["sha256"]
            with np.load(path) as f:
                states=f["states"]
                for k,want in (("hours",np.arange(48,97)),("histories",W.HISTORIES),("cells",W.CELLS),
                               ("release",release),("first_ligand",old),("second_ligand",np.full_like(old,v/B.SCALE))):
                    np.testing.assert_array_equal(f[k],want)
            np.testing.assert_array_equal(states[0],ref[48])
            if v==B.FIRST:
                np.testing.assert_array_equal(states,ref[48:])
            early=D.P.classify(ref[:49])
            tail=D.P.classify(states)
            ends.append(tail[-1])
            ok,members,loss,endpoint,reset=inspect(early,tail)
            np.testing.assert_array_equal(records[name]["passed"],ok)
            assert (members<=tagged).all()
            flags[lv,j]=ok
            joint=ok.all(axis=1)
            rows.append(dict(second=float(v/B.SCALE),level=level,NANOG=int(ok[:,0].sum()),GATA6=int(ok[:,1].sum()),
                             both=int(joint.sum()),release_tagged_endpoint=int(endpoint.sum()),restart_at_48=int(reset.sum()),
                             NANOG_cells=int(members[...,0].sum()),GATA6_cells=int(members[...,1].sum())))
            for h,history in enumerate(W.HISTORIES):
                row=dict(second=float(v/B.SCALE),level=level,history=int(history),both=int(joint[h]),
                         endpoint=int(endpoint[h]),restart_at_48=int(reset[h]))
                for i,label in enumerate(LABELS):
                    row[label+"_first_loss"]=int(loss[h,i])
                    row[label+"_ids"]=" ".join(map(str,W.CELLS[members[h,:,i]]))
                histories.append(row)
        flips=(flags[0,j]!=flags[1,j]).sum(axis=0).tolist()
        joint_flip=int((flags[0,j].all(axis=-1)!=flags[1,j].all(axis=-1)).sum())
        changed=int((ends[0]!=ends[1]).sum())
        checks.append(dict(dose=float(v/B.SCALE),marker_disagreements=flips,joint_disagreements=joint_flip,
                           terminal_cells=changed,flagged=bool(max([joint_flip,*flips])>2 or changed>48*16*.03)))
    agreed=flags.all(axis=0)
    j=int(agreed.all(axis=-1).sum(axis=-1).argmax())
    assert grid[j]==manifest["chosen"]
    summaries={level:describe(grid,panel) for level,panel in zip((*T.R.LEVELS,"both_steps"),(*flags,agreed))}
    comparisons={}
    for lv,level in enumerate(T.R.LEVELS):
        entry=manifest["controls"][lv]
        from pathlib import Path
        path=Path(entry["path"])
        assert S.sha(path)==entry["sha256"]
        with np.load(path) as f:
            states=f["states"]
            for k,want in (("relative_hours",np.arange(97)),("histories",W.HISTORIES),("cells",W.CELLS),
                           ("release",B.parent(lv)[1]),("ligand",np.full(48,grid[j]/B.SCALE))):
                np.testing.assert_array_equal(f[k],want)
        np.testing.assert_array_equal(states[0],B.parent(lv)[0][0])
        member=membership(D.P.classify(states)).all(axis=0)
        constant=(member.sum(axis=1)>=2).all(axis=-1)
        best=flags[lv,j].all(axis=-1)
        no_step=flags[lv,grid==B.FIRST][0].all(axis=-1)
        comparisons[level]=dict(no_step=paired(best,no_step),matched_constant=paired(best,constant),
                                no_step_pass=int(no_step.sum()),matched_constant_pass=int(constant.sum()))
    B.REVIEW.mkdir(parents=True,exist_ok=True)
    for file,table in (("doses.csv",rows),("histories.csv",histories)):
        D.csv_write(B.REVIEW/file,table)
    S.write(B.REVIEW/"assessment.json",dict(summaries=summaries,comparisons=comparisons,checks=checks,doses=len(grid),
        selected=float(grid[j]/B.SCALE),max_balance=max(r["balance"] for r in records.values()),
        runs=S.sha(B.OUT/"runs.json"),tables={f:S.sha(B.REVIEW/f) for f in ("doses.csv","histories.csv")}))
    print("Verified prefixes, retained cell identities, unchanged replay, and matched-control comparisons.")


if __name__=="__main__":
    run()
