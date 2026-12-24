"""Independently count target classes and reproduce paired circuit errors on saved arrays."""
import numpy as np

from benchmarks.stage_response import circuit_four_hour_marker_prediction as study


def check_number(a,b):
    if a is None or b is None:
        assert a is None and b is None
    else:
        np.testing.assert_allclose(a,b,rtol=0,atol=1e-12)


def rank(x):
    below = (x[None,:,:]<x[:,None,:]).mean(1)
    tied = (x[None,:,:]==x[:,None,:]).mean(1)
    q = below+tied/2
    return (1+q[:,0]-q[:,1])/2


def classes(x,bounds):
    n,g = x[...,0]/bounds[1],x[...,1]/bounds[0]
    return np.select([(n>=.8)&(g<=.1),(g>=.8)&(n<=.1),(n>=.25)&(g>=.25)],[0,1,2],default=3)


def recount(x,late,start,baseline,end,bounds,opposing,target):
    counts = np.zeros(4,int)
    losses = []
    mixed, same, strict_n, correct = 0,0,0,0
    metrics = []
    for history in range(24):
        track = x[:,history]
        s = track[baseline].mean(0)
        actual = classes(track[end],bounds) if target=='movie_time' else late[history]
        diff = s-np.median(s,axis=0)
        use = (diff[:,0]*diff[:,1]<0) if opposing else np.ones(16,bool)
        counts += np.bincount(actual[use],minlength=4)
        use &= actual<2
        if not np.any(use):
            continue
        y = (actual[use]==0).astype(float)
        same += int(np.sum(start[history][use]==actual[use]))
        d = track[4:8]-np.median(track[4:8],axis=1,keepdims=True)
        strict_n_call = ((d[:,:,0]>0)&(d[:,:,1]<0)).all(0)
        strict_g_call = ((d[:,:,0]<0)&(d[:,:,1]>0)).all(0)
        strict_n += int(np.sum(use & (strict_n_call|strict_g_call)))
        correct += int(np.sum(use & ((strict_n_call & (actual==0)) | (strict_g_call & (actual==1)))))
        scans = [rank(row) for row in track[4:8]]
        probabilities = np.array([rank(s),np.mean(scans,axis=0),scans[-1],rank(track[3])])[:,use]
        losses.append(np.mean((probabilities-y)**2,axis=1))
        rounded = np.round(probabilities,12)
        acc = np.mean((rounded>.5)*(y==1)+(rounded<.5)*(y==0)+.5*(rounded==.5),axis=1)
        auc = []
        for p in rounded:
            pairs = np.subtract.outer(p[y==1],p[y==0])
            auc.append(((pairs>0)+.5*(pairs==0)).mean() if pairs.size else None)
        mixed += int(0<sum(y)<len(y))
        metrics.append((acc,auc))
    return counts,losses,metrics,(mixed,same,strict_n,correct)


def audit():
    study.verify()
    result = study.read(study.REVIEW/'result.json')
    path = study.REVIEW/'observations.npz'
    assert study.sha(path)==result['snapshot_sha256'] and result['registration_sha256']==study.sha(study.PIN)
    with np.load(path) as z:
        x,bounds,tail = z['markers'],z['bounds'],z['settled_class']
        ticks = z['model_times']
        np.testing.assert_array_equal(z['hours'],[14.5,15,15.5,16,17,18,19,20,26.5,40])
        np.testing.assert_array_equal(z['history_ids'],np.arange(24))
        assert x.shape==(2,2,3,10,24,16,2)
        for ai,age in enumerate([10,50]):
            for hi,half in enumerate([2.3,.5,6.]):
                np.testing.assert_allclose(ticks[ai,hi],age+z['hours']*np.log(2)/half,rtol=0,atol=.001251)
    raw_cfg = study.read(study.PARENT/'registration.json')
    for b,batch in enumerate(raw_cfg['batches']):
        with np.load(study.PARENT/f'batch-{b}.npz') as d:
            terminal = d['state'][:,179:200,0,2,0]
            final = classes(terminal[..., [1,0]],bounds)
            truth = np.where((final==final[:,-1:]).all(1),final[:,-1],3)
            np.testing.assert_array_equal(tail[:,batch['ids']],truth)
    keys = ('snapshot','four_hours','hour20','single16')
    n = 0
    for tag,groups in result['scenarios'].items():
        a,h,lv,movie = tag.split('/')
        ai = [10,50].index(int(a[3:]))
        hi = [2.3,.5,6.].index(float(h[4:]))
        level = int(lv[-1])
        baseline,end = ([1,3],9) if movie=='NG-1' else ([0,1,2,3],8)
        v = x[level,ai,hi]
        for group,saved in groups.items():
            target,cohort = group.split('/')
            c,loss,ms,extra = recount(v,tail[level],classes(v[3],bounds),baseline,end,bounds,cohort=='opposing',target)
            np.testing.assert_array_equal(c,saved['classes'])
            assert len(loss)==saved['informative']
            assert extra==(saved['mixed'],saved['same_at_16'],saved['strict_calls'],saved['strict_correct'])
            for i,k in enumerate(keys):
                check_number(saved['metrics'][k]['brier'],np.mean([v[i] for v in loss]) if loss else None)
                check_number(saved['metrics'][k]['accuracy'],np.mean([z[0][i] for z in ms]) if ms else None)
                auc = [z[1][i] for z in ms if z[1][i] is not None]
                check_number(saved['metrics'][k]['auc'],np.mean(auc) if auc else None)
            for name,i,j in [('waiting',0,2),('averaging_vs_early',0,1),('latest_vs_average',1,2)]:
                delta = [v[i]-v[j] for v in loss]
                check_number(saved['paired'][name]['gain'] if loss else None,np.mean(delta) if loss else None)
            n += 1
    return dict(result_sha256=study.sha(study.REVIEW/'result.json'),groups_verified=n,
                tail_from_parent=True,rank_counts_checked=True,error_accuracy_and_auc_checked=True)


if __name__=='__main__':
    study.write(study.REVIEW/'audit.json',audit())
