"""Read-only predictors of relative chemical roles; no simulation or fate assignment.

Regression folds are complete developmental histories. Spectral features use
the conservative mass-weighted operator, never the random-walk graph.
"""
import numpy as np
from scipy.linalg import expm
from scipy.stats import spearmanr


ATTRIBUTES = (
    'degree', 'log_strength', 'log_volume', 'unstable_loading',
    'polarity_magnitude', 'radial_alignment', 'radius',
    'exposure_proxy', 'log_free_area',
)


def centered(x):
    x = np.asarray(x, dtype=float)
    return x - x.mean(axis=0)


def conservative_graph(delta, volumes):
    d, v = np.asarray(delta, float), np.asarray(volumes, float)
    if d.shape != (len(v), len(v)) or np.any(v <= 0) or not np.isfinite(d).all():
        raise ValueError('Invalid conservative graph')
    scale = max(1., float(np.linalg.norm(d)))
    g = v[:, None]*d
    np.fill_diagonal(g, 0.)
    if (np.min(g) < 0 or np.max(abs(d.sum(1))) > 1e-9*scale or
            np.linalg.norm(g-g.T) > 1e-9*max(1., np.linalg.norm(g))):
        raise ValueError('Graph fails conservation or weighted symmetry')
    symmetric = -np.sqrt(v)[:, None]*d/np.sqrt(v)[None, :]
    values, vectors = np.linalg.eigh(symmetric)
    if (values[0] < -1e-9*scale or
            np.linalg.norm(symmetric@vectors-vectors*values) > 1e-9*scale):
        raise ValueError('Invalid conservative eigensystem')
    return g, values, vectors


def projector_loading(vectors, selected):
    q = np.asarray(vectors)[:, np.asarray(selected, bool)]
    return len(q)*(q*q).sum(1)/q.shape[1] if q.shape[1] else np.zeros(len(q))


def features(row, surfaces, da=.02, db=.55, beta=2., duration=12.):
    v = np.asarray(row['volumes'], float)
    d = np.asarray(row['delta'], float)
    u = np.asarray(row['chemistry'], float)
    c, p = np.asarray(row['centers']), np.asarray(row['polarity'])
    if np.any(u <= 0) or not np.isfinite(u).all():
        raise ValueError('Positive finite chemistry required')
    g, eigenvalues, q = conservative_graph(d, v)
    modal_j = np.array([[[1-da*l, -1], [2*beta, -beta-db*l]] for l in eigenvalues])
    growth = np.linalg.eigvals(modal_j).real.max(1)
    selected = (growth > 1e-10) & (eigenvalues > 1e-10)
    for k in range(len(v)-1):
        if abs(eigenvalues[k+1]-eigenvalues[k]) < 1e-8 and selected[k] != selected[k+1]:
            raise ValueError('Degenerate subspace straddles growth threshold')
    radial = c - v@c/v.sum()
    radius, magnitude = np.linalg.norm(radial, axis=1), np.linalg.norm(p, axis=1)
    if min(radius.min(), magnitude.min(), g.sum(1).min()) <= 0:
        raise ValueError('Undefined direction or isolated node')
    n, eye = len(v), np.eye(len(v))
    j = np.block([[eye+da*d, -eye], [2*beta*eye, -beta*eye+db*d]])
    forecast = (expm(duration*j)@(u-1).ravel())[:n]
    # A second formulation also makes the sign/basis invariance explicit.
    amplitude = (q.T@((u-1)*np.sqrt(v)).T).T
    evolved = np.array([expm(duration*m)@amplitude[:, k] for k, m in enumerate(modal_j)]).T
    modal_forecast = (q@evolved[0])/np.sqrt(v)
    if not np.allclose(forecast, modal_forecast, rtol=1e-10, atol=1e-11):
        raise ValueError('Full and modal linear predictions disagree')
    x = dict(degree=(g > 0).sum(1).astype(float), log_strength=np.log(g.sum(1)),
             log_volume=np.log(v), unstable_loading=projector_loading(q, selected),
             polarity_magnitude=magnitude, radial_alignment=np.sum(radial*p, axis=1)/(radius*magnitude),
             radius=radius, exposure_proxy=np.asarray(surfaces['exposure_proxy']),
             log_free_area=np.log(surfaces['free_area']),
             initial_log_a=centered(np.log(u[0])), initial_log_b=centered(np.log(u[1])),
             linear_forecast=centered(forecast))
    if not all(np.isfinite(a).all() for a in x.values()):
        raise ValueError('Nonfinite feature')
    return {k:a.tolist() for k, a in x.items()}, dict(
        eigenvalues=eigenvalues.tolist(), uniform_growth=growth.tolist(),
        unstable_modes=int(selected.sum()), modal_error=float(abs(forecast-modal_forecast).max()))


def surface_attributes(phi, dx):
    """One input stack, per-cell float64 working arrays; no phase-field copy saved."""
    occupied = np.zeros(phi.shape[1:], dtype=float)
    for field in phi:
        f = field.astype(float)
        occupied += f*f*(3-2*f)
    proxy, area, volume, checks = [], [], [], []
    for field in phi:
        f = field.astype(float)
        h, shell = f*f*(3-2*f), f*(1-f)
        free = 1-np.clip(2*(occupied-h), 0, 1)
        s = float(np.sum(shell*free)/np.sum(shell))
        # Algebraically separate model formulation, guarding extraction errors.
        check = 1-float(np.sum(shell*np.clip(2*(occupied-h), 0, 1))/np.sum(shell))
        gradient = np.gradient(h, dx)
        length = np.sqrt(sum(a*a for a in gradient))
        proxy.append(s); area.append(float(np.sum(length*free)*dx**3))
        volume.append(float(np.sum(h)*dx**3)); checks.append(abs(s-check))
    if not (np.isfinite(area).all() and min(area)>0 and min(proxy)>=0 and max(proxy)<=1):
        raise ValueError('Invalid surface extraction')
    return dict(exposure_proxy=proxy, free_area=area, volume=volume,
                formulation_error=max(checks))


def outcome(rows, window):
    selected = [r for r in rows if window[0]-1e-9 <= r['time'] <= window[1]+1e-9]
    if not selected or abs(selected[0]['time']-window[0])>1e-8 or abs(selected[-1]['time']-window[1])>1e-8:
        raise ValueError('Outcome window not covered')
    loga = np.log(np.array([r['chemistry'][0] for r in selected]))
    return (loga-loga.mean(1, keepdims=True)).mean(0)


def model_specs():
    initial = ['initial_log_a', 'initial_log_b']
    specs = dict(zero=[], initial_chemistry=initial)
    for name in (*ATTRIBUTES, 'linear_forecast'):
        specs[name] = [name]
        specs['chemistry_plus_'+name] = initial+[name]
    return specs


def ridge_predict(train_x, train_y, test_x, penalty=.1):
    """Scale only on training data; minimize mean SSE + penalty*||coefficient||²."""
    x, y, t = np.asarray(train_x), np.asarray(train_y), np.asarray(test_x)
    if x.shape[1] == 0:
        return np.zeros(len(t)), dict(scale=[], coefficients=[], retained=[])
    scale = np.sqrt(np.mean(x*x, axis=0))
    keep = scale > 1e-14
    a, b = x[:, keep]/scale[keep], t[:, keep]/scale[keep]
    w = np.linalg.solve(a.T@a/len(y)+penalty*np.eye(keep.sum()), a.T@y/len(y))
    return b@w, dict(scale=scale.tolist(), coefficients=w.tolist(), retained=keep.tolist())


def metrics(y, prediction, deadbands):
    y, prediction = np.asarray(y), np.asarray(prediction)
    # Each row is one context. Average context scores, not branch-as-history inference.
    mse = np.mean((prediction-y)**2)
    variance = np.mean(y*y)
    correlations = [float(spearmanr(a,b).statistic) if np.ptp(b)>0 else None
                    for a,b in zip(y, prediction)]
    labels = {}
    for margin in deadbands:
        context_scores = []
        excluded = 0
        for a,b in zip(y,prediction):
            mask = abs(a)>margin
            excluded += int((~mask).sum())
            high, low = mask & (a>0), mask & (a<0)
            if high.any() and low.any():
                context_scores.append(float(.5*((b[high]>0).mean()+(b[low]<0).mean())))
        labels[str(margin)] = dict(balanced_accuracy=float(np.mean(context_scores)) if context_scores else None,
                                  excluded=excluded, contexts=len(context_scores))
    return dict(mse=float(mse), r2=float(1-mse/variance),
                rank_correlation=float(np.mean(correlations)) if all(c is not None for c in correlations) else None,
                role_scores=labels)


def analyze(records, config):
    fits, predictions = [], []
    for clock in config['clocks']:
        group = [r for r in records if r['clock']==clock]
        for window in config['windows']:
            for model, columns in model_specs().items():
                x = np.concatenate([centered(np.array([r['features'][k] for k in columns]).T)
                                    if columns else np.empty((len(r['ids']),0)) for r in group])
                y = np.concatenate([r['outcomes'][window] for r in group])
                histories = np.concatenate([np.repeat(r['history'],len(r['ids'])) for r in group])
                for h in config['histories']:
                    test = histories==h
                    pred, fit = ridge_predict(x[~test],y[~test],x[test],config['ridge_penalty'])
                    selected = [r for r in group if r['history']==h]
                    shape = (len(selected), len(selected[0]['ids']))
                    fits.append(dict(clock=clock,window=window,model=model,history=h,
                                     **metrics(y[test].reshape(shape),pred.reshape(shape),config['deadbands']),fit=fit))
                    for r,p in zip(selected,pred.reshape(shape)):
                        predictions.append(dict(clock=clock,window=window,model=model,history=h,
                                                branch=r['branch'],ids=r['ids'],prediction=p.tolist()))
    return dict(fits=fits,predictions=predictions)


def sister_summary(record, values):
    p, y = np.asarray(record['parents']), np.asarray(values)
    i,j = np.triu_indices(len(y),1)
    same = p[i]==p[j]
    if same.sum()!=8 or len(np.unique(p))!=8:
        raise ValueError('Expected eight terminal sister pairs')
    squared = (y[i]-y[j])**2/np.var(y)
    s, other = float(squared[same].mean()), float(squared[~same].mean())
    return dict(sister_pairs=int(same.sum()), nonsister_pairs=int((~same).sum()),
                sister_normalized_difference=s,nonsister_normalized_difference=other,
                sister_to_nonsister_ratio=s/other)
