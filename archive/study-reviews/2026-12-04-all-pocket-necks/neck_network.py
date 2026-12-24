"""Conservative reconstruction and pressure loading on multiple simultaneous necks."""
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq, root
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

COMPLIANCE = .04
RESISTANCE, RELAXATION, DECAY = .02, .25, .02
SPATIAL_HALF_SPAN = .06
WIDTH, AREA, MARGIN = .002, 1e-6, .01
TOL = 1e-11


class EdgeNetwork:
    def __init__(self, g, geo, neck, normals, offsets, intervals, modes, blocked):
        self.g, self.geo, self.neck = g, geo, neck
        self.normals,self.offsets = normals, offsets/geo.R0
        self.intervals = intervals
        self.a,self.b = g.edge.T
        self.keys = [tuple(sorted((g.pairs[a],g.pairs[b]))) for a,b in g.edge]
        self.lift = np.array([modes.get(k,0.) for k in self.keys])
        self.blocked = np.array([key in blocked for key in self.keys],dtype=bool)
        self.engaged = np.array([key in modes for key in self.keys],dtype=bool)
        self.coords = np.linspace(0.,1.,intervals+1)
        y = g.length[:,None]*self.coords
        center = g.z.mean(axis=1)
        self.mode = np.maximum(0.,1-((y-center[:,None])/SPATIAL_HALF_SPAN)**2)**2
        self.projected_sq = (y[:,None,:]-g.z[:,:,None])**2
        half = np.ones(intervals+1); half[[0,-1]] = .5
        self.weights = half*self.mode
        self.zone_norm = self.weights.sum(axis=1)*DECAY
        self.support = self.zone_norm>1e-12
        self.lift[~self.support] = 0.
        self.engaged &= self.support
        self.instances = {}
        self.adapted = SimpleNamespace(i=self.a,j=self.b,x=g.xyz,normal=g.normals,p=g.z[:,0],q=g.z[:,1],
                                       d=g.d[:,0],e=g.d[:,1],length=g.length,hull_volume=g.dry_volume,radii=g.radius)
        self.shape = SimpleNamespace(CAP_HEIGHT=geo.CAP_HEIGHT,THETA=geo.THETA,WATER_FRACTION=.01)
        self.storage = SimpleNamespace(storage=True)
        self.previous = None
        self.failures = []

    def model(self,e):
        if e not in self.instances:
            self.instances[e] = self.neck.Slit(self.shape,self.adapted,e,self.intervals)
        return self.instances[e]

    def section(self,e,free):
        throat = self.model(e)
        return throat.section(throat.lines(free,self.lift[e]))

    def near(self,owned,potential):
        # Uniform maximum lift bounds reach beyond the true localized mode.
        r = self.g.radius(owned)[self.g.edge] + self.lift[:,None]/(2*np.tan(self.geo.THETA))
        h = np.sqrt(np.maximum(0.,r*r-self.g.d*self.g.d))
        lo = np.maximum(0.,np.max(self.g.z-h,axis=1))
        hi = np.minimum(self.g.length,np.min(self.g.z+h,axis=1))
        return np.flatnonzero(potential & (hi>lo) & (r>self.g.d).all(axis=1))

    def cavity_volume(self,e,free_pair):
        return self.neck.LENGTH/self.model(e).volume_unit*self.section(e,free_pair).area

    def solve_group(self,owned,free,edges):
        if len(edges)==1:
            e = int(edges[0])
            pair = self.g.edge[e]
            try:
                v,s = self.model(e).reconstruct(owned[pair],self.lift[e],self.storage)
            except self.neck.InfeasibleNeck:
                return None,e
            return dict(free=(pair,v),edge=edges,store=np.array([s])),None

        nodes,idx = np.unique(self.g.edge[edges],return_inverse=True)
        idx = idx.reshape(-1,2)
        target = owned[nodes]
        guess = np.minimum(free[nodes],target)

        def residuals(x):
            v = np.maximum(x,0.)**3
            store = np.array([self.cavity_volume(int(e),v[pair]) for e,pair in zip(edges,idx,strict=True)])
            total = .5*np.bincount(idx.ravel(),np.repeat(store,2),minlength=len(nodes))
            return x**3+total-target,store

        fit = root(lambda x: residuals(x)[0],np.cbrt(guess),tol=1e-9)
        residual,store = residuals(fit.x)
        if np.min(fit.x)>=0. and np.linalg.norm(residual,np.inf)<TOL:
            return dict(free=(nodes,fit.x**3),edge=edges,store=store),None
        # A bounded coordinate solve distinguishes an infeasible neck from
        # a nonlinear iteration that simply stalled near an empty lobe.
        v = np.clip(fit.x,0.,np.cbrt(target))**3 if np.isfinite(fit.x).all() else guess.copy()
        touching = [np.flatnonzero(np.any(idx==j,axis=1)) for j in range(len(nodes))]
        for _ in range(100):
            old = v.copy()
            for j,neighbors in enumerate(touching):
                def f(x):
                    v[j] = x**3
                    return v[j]+.5*sum(self.cavity_volume(int(edges[k]),v[idx[k]]) for k in neighbors)-target[j]
                upper = np.cbrt(target[j])
                bottom,top = f(0.),f(upper)
                if bottom>=0.:
                    v[j] = 0.
                elif top<=0.:
                    v[j] = target[j]
                else:
                    v[j] = brentq(f,0.,upper,xtol=2e-14)**3
            if np.max(abs(v-old))<TOL/10:
                break
        residual,store = residuals(np.cbrt(v))
        if np.linalg.norm(residual,np.inf)<TOL:
            return dict(free=(nodes,v),edge=edges,store=store),None
        worst = int(np.argmax(residual))
        overlap = touching[worst]
        if residual[worst]>TOL and v[worst]<TOL and store[overlap].max()>0:
            return None,int(edges[overlap[store[overlap].argmax()]])
        raise ValueError(("Coupled neck storage solver did not converge", edges.tolist(), residual.tolist()))

    def recover(self,owned,t):
        n = len(owned)
        while True:
            guess = np.minimum(owned,self.previous) if self.previous is not None else owned
            wet = (owned[self.g.edge]>=self.geo.WET).all(axis=1)
            possible = (wet|self.engaged)&self.support&~self.blocked
            selected = self.near(owned,possible)
            free = owned.copy()
            store = np.zeros(len(self.a))
            bad = None
            if len(selected):
                a,b = self.g.edge[selected].T
                graph = coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n))
                _,labels = connected_components(graph.tocsr(),directed=False)
                for label in np.unique(labels[a]):
                    slot = selected[labels[a]==label]
                    res,bad = self.solve_group(owned,guess,slot)
                    if bad is not None:
                        break
                    node,vol = res["free"]
                    free[node] = vol
                    store[res["edge"]] = res["store"]
            if bad is not None:
                self.remove(bad,t,"insufficient_water_for_shared_neck")
                continue
            reconstructed = free+.5*np.bincount(self.g.edge.ravel(),np.repeat(store,2),minlength=n)
            error = np.max(abs(reconstructed-owned))
            if error>1e-9 or free.min()<-1e-13:
                raise ValueError(("Invalid shared pocket volume",error,float(free.min())))
            clearance = self.g.clearance(self.g.radius(free))
            width,area,mobility = self.g.apertures(free)
            rim_clearance = clearance[self.g.edge].min(axis=1)
            active_storage = np.flatnonzero(store>0.)
            for e in active_storage:
                x = self.section(int(e),free[self.g.edge[e]])
                if abs(store[e]-self.neck.LENGTH*x.area/self.model(int(e)).volume_unit)>2e-10:
                    raise ValueError("Geometric slit volume does not match multi-edge storage")
                width[e],area[e],mobility[e] = x.width,x.area,x.conductance
                loc = self.model(int(e))
                points = loc.start+np.array(x.bounds)[:,None]*loc.direction
                rim_clearance[e] = min(rim_clearance[e]-self.lift[e]/2.,
                                       float(np.min(self.offsets-points@self.normals.T)
                                             -(self.neck.LENGTH+x.max_gap+self.lift[e])/2))
                if rim_clearance[e]<=0.:
                    bad = int(e)
                    break
            if bad is not None:
                self.remove(bad,t,"neck_boundary_clearance")
                continue
            self.previous = free
            return free,store,clearance,width,area,mobility,rim_clearance,error

    def remove(self,e,t,cause):
        self.blocked[e] = True
        self.lift[e] = 0.
        self.engaged[e] = False
        self.failures.append(dict(edge=self.keys[e],time=float(t),cause=cause))

    def advance(self,free,pressure,area,dt):
        pair_vol = free[self.g.edge]
        wet = (pair_vol>=self.geo.WET).all(axis=1)
        hold = self.engaged & (area>0.) & (pair_vol>1e-13).all(axis=1)
        self.engaged = (wet|hold)&self.support&~self.blocked
        self.lift[~self.engaged] = 0.
        ix = np.flatnonzero(self.engaged)
        if len(ix)==0:
            return
        r2 = self.g.radius(free)[self.g.edge[ix]][:,:,None]**2
        reach = r2>self.projected_sq[ix]
        half = np.sqrt(np.maximum(0.,r2-self.projected_sq[ix]))
        d = self.g.d[ix,:,None]
        lo,hi = np.maximum(0.,d-half),d+half
        lateral = DECAY*(np.exp(-lo/DECAY)-np.exp(-hi/DECAY))*reach
        loaded = np.einsum("ijk,ik->ij",lateral,self.weights[ix])
        force = ((pressure[self.g.edge[ix]]-RESISTANCE)*loaded).sum(axis=1)/(2*self.zone_norm[ix])
        self.lift[ix] += -np.expm1(-dt/RELAXATION)*(np.maximum(0.,COMPLIANCE*force)-self.lift[ix])

    def export(self):
        return ({key:float(self.lift[i]) for i,key in enumerate(self.keys) if self.engaged[i]},
                {key for i,key in enumerate(self.keys) if self.blocked[i]})
