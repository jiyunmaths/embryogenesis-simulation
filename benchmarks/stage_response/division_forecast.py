"""Two prespecified, predivision-only fluorescence forecasts and balanced scores."""
import numpy as np


def fit_predivision(times,values,baseline):
    t=np.asarray(times,dtype=float);y=np.asarray(values,dtype=float)
    if t.ndim!=1 or t.shape!=y.shape or len(t)<2:raise ValueError('Insufficient training data')
    if not np.isfinite(t).all() or not np.isfinite(y).all():raise ValueError('Nonfinite training data')
    if np.any(t>0) or np.any(t< -2):raise ValueError('Training outside predivision window')
    if len(np.unique(t))!=len(t):raise ValueError('Duplicate training times')
    if not np.isfinite(baseline) or baseline<=0 or baseline!=float(np.median(y)):raise ValueError('Invalid baseline')
    centered=t-t.mean();slope=float(np.dot(centered,y-y.mean())/np.dot(centered,centered))
    intercept=float(y.mean()-slope*t.mean())
    return dict(constant=dict(intercept=float(baseline),slope=0.),linear=dict(intercept=intercept,slope=slope))


def balanced_score(residuals):
    if len(residuals)!=2 or any(len(d)!=2 for d in residuals):raise ValueError('Expected two daughters and hours')
    for d in residuals:
        for x in d:
            if len(x)==0 or not np.isfinite(x).all():raise ValueError('Missing/nonfinite observation bin')
    mae=[float(np.mean([np.mean(np.abs(d[h])) for d in residuals])) for h in range(2)]
    bias=[float(np.mean([np.mean(d[h]) for d in residuals])) for h in range(2)]
    return dict(mae=dict(hour1=mae[0],hour2=mae[1],combined=float(np.mean(mae))),
                bias=dict(hour1=bias[0],hour2=bias[1],combined=float(np.mean(bias))))


def forecast_event(observations,event,marker,frame_hours=.25):
    if not event['primary_eligible']:raise ValueError('Ineligible event')
    source=event['markers'][marker]
    if source['reasons']:raise ValueError('Marker unavailable')
    pre=source['pre_observation_indices'];bins=source['daughter_bin_indices'];f=event['mother_frame']
    t=(observations['frame'][pre]-f)*frame_hours;y=observations[marker][pre];baseline=source['baseline']
    fitted=fit_predivision(t,y,baseline);out={}
    for model,params in fitted.items():
        predictions=[];residuals=[];nonpositive=0
        for d in bins:
            pp=[];rr=[]
            for ids in d:
                time=(observations['frame'][ids]-f)*frame_hours
                if not np.all((time>0)&(time<=2)):raise ValueError('Target outside postdivision window')
                pred=params['intercept']+params['slope']*time
                nonpositive+=int((pred<=0).sum());pp.append(pred.tolist())
                rr.append((pred-observations[marker][ids])/baseline)
            predictions.append(pp);residuals.append(rr)
        out[model]=dict(coefficients=params,predictions=predictions,nonpositive_predictions=nonpositive,
                        scores=balanced_score(residuals))
    return dict(pre_indices=pre,pre_samples=len(pre),baseline=baseline,target_indices=bins,models=out)


def mean_scores(rows):
    if not rows:raise ValueError('Empty score set')
    return {kind:{h:float(np.mean([r[kind][h] for r in rows])) for h in ['hour1','hour2','combined']} for kind in ['mae','bias']}
