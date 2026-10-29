"""Continuous expression-distribution and cell-matched response measurements."""
from math import gcd
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from scipy.stats import wasserstein_distance


def profiles(state,n):
    y=np.asarray(state)
    if np.any(y[...,:2*n]<=0):raise ValueError('Positive intracellular activities required')
    return np.stack([np.log(y[...,:n]),np.log(y[...,n:2*n])],axis=-1)


def profile_distance(left,right):
    """Equal-cell-mass W1 with RMS Euclidean cost in (log N, log G).

    Integer replication converts uniform empirical masses to an exact balanced
    assignment. No binning, clustering, type labels or learned scales enter.
    """
    a,b=np.asarray(left),np.asarray(right)
    if a.ndim!=2 or b.ndim!=2 or a.shape[1]!=2 or b.shape[1]!=2 or not len(a) or not len(b):
        raise ValueError('Nonempty two-dimensional profiles required')
    n,m=len(a),len(b);common=gcd(n,m)
    costs=cdist(a,b)/np.sqrt(2)
    expanded=np.repeat(np.repeat(costs,m//common,axis=0),n//common,axis=1)
    i,j=linear_sum_assignment(expanded)
    return float(expanded[i,j].mean())


def expression_response(path,times,endpoint,graph,source_ids,sham_path,config):
    n=len(graph['ids']);ns=len(source_ids)
    mapping=np.array([list(source_ids).index(i) for i in graph['origin_ids']])
    actual=profiles(path,n);reference=profiles(sham_path,ns)
    null=reference[:,mapping]
    d0=profile_distance(null[-1],reference[-1]);d1=profile_distance(actual[-1],reference[-1])
    late=times>=times[-1]-config['late_window']-1e-9
    response=np.sqrt(np.mean((actual-null)**2,axis=(1,2)))
    drift=float(np.max(abs(actual[late]-actual[-1])))
    stationary=bool(endpoint['residual']<config['limits']['residual'] and endpoint['growth']<config['limits']['growth']
                    and drift<config['continuous_limits']['late_drift'])
    return dict(null_distance=d0,final_distance=d1,distance_reduction=d0-d1,
                marginal_reductions=[float(wasserstein_distance(null[-1,:,j],reference[-1,:,j])-
                                            wasserstein_distance(actual[-1,:,j],reference[-1,:,j])) for j in range(2)],
                final_cell_rms=float(response[-1]),peak_cell_rms=float(response.max()),
                late_drift_log=drift,stationary=stationary)


def continuous_decision(measures,qualified,config):
    values=[m['distance_reduction'] for m in measures];guard=config['continuous_limits']['effect_guard']
    if not qualified:label='numerically_excluded'
    elif not all(m['stationary'] for m in measures):label='unsettled'
    elif min(values)>guard:label='closer'
    elif max(values)<-guard:label='farther'
    else:label='small_or_uncertain'
    return dict(classification=label,reduction_range=[min(values),max(values)])
