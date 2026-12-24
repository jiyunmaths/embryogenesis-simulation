"""Two-way (cells x replicates) ICC of a fate indicator: null bias, and SE, for 6 gain vectors x 8 noise replicates x 16 cells with composition held fixed per history (toy)."""
import numpy as np
def icc(Y):   # vectors, cells, reps
    V, n, R = Y.shape; msb = mse = 0.
    for y in Y:
        g = y.mean(); c = y.mean(1); r = y.mean(0); msb += R*((c-g)**2).sum()/(n-1); mse += ((y-c[:, None]-r[None]+g)**2).sum()/((n-1)*(R-1))
    msb /= V; mse /= V; return (msb-mse)/(msb+(R-1)*mse)
rng = np.random.default_rng(0)
def sim(w, V, R, n=16, k=8):    # fate: the k cells with lowest w*gain + (1-w)*fresh noise become N
    g = rng.standard_normal((V, n)); Y = np.zeros((V, n, R))
    for v in range(V):
        for r in range(R):
            s = w*g[v]+np.sqrt(1-w*w)*rng.standard_normal(n); Y[v, np.argsort(s)[:k], r] = 1
    return icc(Y)
for V, R in ((6, 8), (12, 4), (8, 6)):
    for w in (0., .3, .5, .7, .9, .97, 1.):
        x = [sim(w, V, R) for _ in range(300)]; print(V, R, 'w', w, 'mean', np.mean(x).round(3), 'SD', np.std(x).round(3))
