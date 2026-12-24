"""Audit continuous membership, loss times and concentration windows for the three horizons."""
import numpy as np

from benchmarks.stage_response import ligand_maintenance_time as A

M,T,D=A.M,A.T,A.D


def summarize(grid,flags):
    counts=flags.sum(axis=2)
    summary={}
    for j,hour in enumerate(A.AGES):
        n,g,both=counts[:,j].T
        successes=np.flatnonzero(both==len(T.INDEX))
        best=int(both.max())
        row=dict(best=best,best_doses=[grid[i] for i in np.flatnonzero(both==best)],
                 all_doses=[grid[i] for i in successes],
                 any_joint_loss_at_higher_dose=int((flags[:-1,j,:,2]&~flags[1:,j,:,2]).any(axis=0).sum()))
        for field,col in (("both",both),("NANOG",n),("GATA6",g)):
            hits=np.flatnonzero(col==len(T.INDEX))
            first=int(hits[0]) if len(hits) else None
            row[field]=dict(lowest=grid[first] if first is not None else None,
                            previous=grid[first-1] if first is not None and first>0 else None,
                            previous_count=int(col[first-1]) if first is not None and first>0 else None,
                            highest=grid[hits[-1]] if len(hits) else None)
        summary[str(hour)]=row
    return summary


def score_axis(axis,grid,records):
    all_flags=np.empty((2,len(grid),len(A.AGES),len(T.INDEX),3),bool)
    doses,histories,checks=[],[],[]
    for j,v in enumerate(grid):
        endpoints=[]
        for lv,level in enumerate(T.R.LEVELS):
            key=M.name(axis,v,lv)
            path=A.OUT/f"{key}.npz"
            record=records[key]
            assert M.S.sha(path)==record["sha256"]
            release,b,h,_,_,high_path=M.parent(lv)
            with np.load(path) as f:
                states=f["states"]
                for k,want in (("histories",M.W.HISTORIES),("cells",M.W.CELLS),("relative_hours",np.arange(97)),
                               ("release",release),("ligand",M.concentration(axis,v,b,h))):
                    np.testing.assert_array_equal(f[k],want)
            np.testing.assert_array_equal(states[0],high_path[0])
            x=D.P.classify(states)
            endpoints.append(x[list(A.AGES)])
            release_tags=np.stack([x[0]==i for i in (0,1)],axis=-1)
            members=release_tags.copy()
            first_loss=np.full((len(T.INDEX),2),-1)
            for t,cl in enumerate(x):
                current=np.stack([cl==i for i in (0,1)],axis=-1)
                members &= current
                passing=members.sum(axis=1)>=2
                first_loss[(first_loss<0)&~passing]=t
                if t not in A.AGES:
                    continue
                age=A.AGES.index(t)
                # A direct fixed-ID intersection checks the sequential calculation.
                for band in (0,1):
                    np.testing.assert_array_equal(members[...,band],(x[:t+1]==band).all(axis=0))
                both=passing.all(axis=1)
                result=all_flags[lv,j,age]
                result[:,:2]=passing
                result[:,2]=both
                np.testing.assert_array_equal(result,np.asarray(record["passing"])[age])
                endpoint=(current.sum(axis=1)>=2).all(axis=1)
                tagged_endpoint=((current&release_tags).sum(axis=1)>=2).all(axis=1)
                assert np.all(both<=tagged_endpoint) and np.all(tagged_endpoint<=endpoint)
                doses.append(dict(axis=axis,dose=v/M.SCALES[axis],step=level,hours=t,
                    NANOG=int(passing[:,0].sum()),GATA6=int(passing[:,1].sum()),both=int(both.sum()),
                    end_both=int(endpoint.sum()),end_release_tagged=int(tagged_endpoint.sum()),
                    NANOG_cells=int(members[...,0].sum()),GATA6_cells=int(members[...,1].sum()),
                    raises_above_plateau=int((M.concentration(axis,v,b,h)>h).sum())))
                for k,history in enumerate(M.W.HISTORIES):
                    histories.append(dict(axis=axis,dose=v/M.SCALES[axis],step=level,hours=t,history=int(history),
                        both=int(both[k]),endpoint=int(endpoint[k]),NANOG_first_loss=int(first_loss[k,0]),
                        GATA6_first_loss=int(first_loss[k,1]),NANOG_ids=" ".join(map(str,M.W.CELLS[members[k,:,0]])),
                        GATA6_ids=" ".join(map(str,M.W.CELLS[members[k,:,1]]))))
            assert not (all_flags[lv,j,1:]&~all_flags[lv,j,:-1]).any()
            if record["prior"]:
                assert int(all_flags[lv,j,0,:,2].sum())==A.parent_runs()[key]["retained"]
        for age,hour in enumerate(A.AGES):
            flips=(all_flags[0,j,age]!=all_flags[1,j,age]).sum(axis=0)
            changed=int((endpoints[0][age]!=endpoints[1][age]).sum())
            checks.append(dict(axis=axis,dose=v/M.SCALES[axis],hours=hour,disagreements=flips.tolist(),
                               endpoint_labels=changed,flagged=bool((flips>2).any() or changed>.03*48*16)))
    values=[v/M.SCALES[axis] for v in grid]
    summary={k:summarize(values,panel) for k,panel in zip((*T.R.LEVELS,"both_steps"),
                                                        (*all_flags,all_flags.all(axis=0)))}
    return summary,doses,histories,checks


def run():
    A.verify()
    manifest=M.S.read(A.OUT/"runs.json")
    assert manifest["pin"]==M.S.sha(A.PIN)
    extra=A.refinement(manifest["cases"])
    assert extra==manifest["refinement"]
    summary,counts,histories,checks={},{},[],[]
    dose_rows=[]
    for axis,base in A.GRIDS.items():
        summary[axis],rows,hs,cs=score_axis(axis,sorted(set(base)|set(extra[axis])),manifest["cases"])
        dose_rows.extend(rows)
        histories.extend(hs)
        checks.extend(cs)
        counts[axis]=len(base)+len(extra[axis])
    A.REVIEW.mkdir(parents=True,exist_ok=True)
    for file,rows in (("doses.csv",dose_rows),("histories.csv",histories)):
        D.csv_write(A.REVIEW/file,rows)
    M.S.write(A.REVIEW/"assessment.json",dict(results=summary,dose_count=counts,checks=checks,
        max_balance=max(x["balance"] for x in manifest["cases"].values()),
        prefix_checks=sum(x["prior"] for x in manifest["cases"].values()),
        hashes={f:M.S.sha(A.REVIEW/f) for f in ("doses.csv","histories.csv")},runs=M.S.sha(A.OUT/"runs.json")))
    print("Verified 24/48/96-hour membership, parent controls, and timestep comparisons.")


if __name__=="__main__":
    run()
