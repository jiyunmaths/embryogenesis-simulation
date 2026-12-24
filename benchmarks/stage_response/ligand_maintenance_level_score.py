"""Audit retained cell IDs and identify lowest sampled ligand concentrations."""
import numpy as np

from benchmarks.stage_response import ligand_maintenance_level as M

T, D = M.T, M.D


def first_bracket(grid, flags, target):
    hits = np.flatnonzero(flags.sum(axis=1)>=target)
    if not len(hits):
        return None
    j = int(hits[0])
    return dict(lowest=grid[j], passing=int(flags[j].sum()),
                previous=grid[j-1] if j else None, previous_passing=int(flags[j-1].sum()) if j else None)


def assess(axis, grid, runs):
    history_rows, lowest_rows, counts, checks = [], [], [], []
    masks = np.empty((len(grid),2,len(T.INDEX),3),bool)
    doses = np.empty(masks.shape[:-1])
    for j,value in enumerate(grid):
        terminal = []
        for lv,level in enumerate(T.R.LEVELS):
            key = M.name(axis,value,lv)
            path = M.OUT / f"{key}.npz"
            assert M.S.sha(path)==runs[key]["sha256"]
            release, baseline, high, _, base_path, high_path = M.parent(lv)
            with np.load(path) as f:
                obs = f["states"]
                clamp = f["ligand"]
                for k,want in (("cells",M.W.CELLS),("histories",M.W.HISTORIES),("release",release),
                               ("axis",axis),("value",value),("baseline",baseline),("high",high),
                               ("relative_hours",np.arange(M.FOLLOW+1))):
                    np.testing.assert_array_equal(f[k],want)
            expected = M.concentration(axis,value,baseline,high)
            np.testing.assert_array_equal(clamp,expected)
            np.testing.assert_array_equal(obs[0],high_path[0])
            if axis=="fraction" and value in (0,1000):
                np.testing.assert_array_equal(obs,base_path if value==0 else high_path)
            classes = D.P.classify(obs)
            terminal.append(classes[-1])
            kept = np.stack([(classes==i).all(axis=0) for i in (0,1)],axis=-1)
            # Independent sequential intersection, retaining cell IDs from the release reading.
            running = np.stack([classes[0]==i for i in (0,1)],axis=-1)
            for current in classes[1:]:
                for i in (0,1):
                    running[...,i] &= current==i
            np.testing.assert_array_equal(kept,running)
            ok = kept.sum(axis=1)>=2
            mask = masks[j,lv]
            mask[:,0], mask[:,1], mask[:,2] = ok[:,0], ok[:,1], ok.all(axis=1)
            doses[j,lv] = clamp
            assert mask[:,2].sum()==runs[key]["retained"]
            counts.append(dict(axis=axis,level=level,dose=value/M.SCALES[axis],
                               NANOG=int(mask[:,0].sum()),GATA6=int(mask[:,1].sum()),both=int(mask[:,2].sum()),
                               ligand_min=float(clamp.min()),ligand_median=float(np.median(clamp)),
                               ligand_max=float(clamp.max()),above_own_plateau=int((clamp>high).sum())))
            for h,history in enumerate(M.W.HISTORIES):
                history_rows.append(dict(axis=axis,level=level,dose=value/M.SCALES[axis],history=int(history),
                                         release_age=int(release[h]),ligand=float(clamp[h]),both=int(mask[h,2]),
                                         NANOG_ids=" ".join(map(str,M.W.CELLS[kept[h,:,0]])),
                                         GATA6_ids=" ".join(map(str,M.W.CELLS[kept[h,:,1]]))))
        flips = (masks[j,0]!=masks[j,1]).sum(axis=0)
        end = int((terminal[0]!=terminal[1]).sum())
        checks.append(dict(axis=axis,dose=value/M.SCALES[axis],flips=flips.tolist(),end=end,
                           flagged=bool((flips>2).any() or end>terminal[0].size*.03)))
    physical_grid = [v/M.SCALES[axis] for v in grid]
    summaries = {}
    for lv,level in enumerate((*T.R.LEVELS,"both_steps")):
        ok = masks[:,lv] if lv<2 else masks.all(axis=1)
        both = ok[...,2]
        firsts = {}
        for field,i in (("NANOG",0),("GATA6",1),("both",2)):
            firsts[field]={str(target):first_bracket(physical_grid,ok[...,i],target) for target in M.TARGETS}
        nonmonotone = (both[:-1]&~both[1:]).any(axis=0)
        peak = int(both.sum(axis=1).max())
        summaries[level] = dict(thresholds=firsts,nonmonotone=int(nonmonotone.sum()),
                                max_passing=peak,peak_doses=[v for v,n in zip(physical_grid,both.sum(axis=1)) if n==peak])
        for h,history in enumerate(M.W.HISTORIES):
            passing = np.flatnonzero(both[:,h])
            k = int(passing[0]) if len(passing) else None
            lowest_rows.append(dict(axis=axis,level=level,history=int(history),
                                    lowest_dose=physical_grid[k] if k is not None else None,
                                    previous_dose=physical_grid[k-1] if k is not None and k>0 else None,
                                    ligand_fine_or_level=float(doses[k,min(lv,1) if lv<2 else 0,h]) if k is not None else None,
                                    lost_at_higher_dose=int(nonmonotone[h])))
    return summaries, counts, checks, history_rows, lowest_rows


def run():
    M.verify()
    manifest = M.S.read(M.OUT / "runs.json")
    assert manifest["pin"]==M.S.sha(M.PIN)
    extra = M.refinement(manifest["cases"])
    assert extra==manifest["refinement"]==M.S.read(M.OUT/"refinement.json")
    summaries, counts, checks, histories, lowest = {}, [], [], [], []
    for axis,base in M.GRIDS.items():
        grid = sorted(set(base)|set(extra[axis]))
        summaries[axis],c,a,h,l = assess(axis,grid,manifest["cases"])
        counts.extend(c)
        checks.extend(a)
        histories.extend(h)
        lowest.extend(l)
    M.REVIEW.mkdir(parents=True, exist_ok=True)
    tables = {"doses.csv":counts,"histories.csv":histories,"lowest_by_history.csv":lowest}
    for filename,rows in tables.items():
        D.csv_write(M.REVIEW/filename,rows)
    M.S.write(M.REVIEW/"assessment.json",dict(summary=summaries,refinement=extra,checks=checks,
              table_hashes={k:M.S.sha(M.REVIEW/k) for k in tables},runs_sha256=M.S.sha(M.OUT/"runs.json"),
              max_balance_residual=max(v["max_balance_residual"] for v in manifest["cases"].values())))
    print("Verified both archived controls, all retained identities, dose intervals and timestep comparisons.")


if __name__=="__main__":
    run()
