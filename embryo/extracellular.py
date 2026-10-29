"""Finite extracellular compartments coupled to continuously active regulators.

Only exchange conserves extracellular amount. Production and degradation are
explicit sources/sinks; no normalized reception average substitutes for flux.
"""
import numpy as np

from .regulation import RegulatoryNetwork


def clearance_rates(capacities, cell_sites, bulk_decay, cell_uptake):
    """Effective concentration loss from extracellular decay and cell uptake.

    In the tau_F-scaled amount balance, loss is E*k_ext*F + C*U*F.
    U is a per-cell clearance capacity (volume in reference units), not a
    concentration decay rate. Empty sites carry bulk loss but no cell uptake.
    This linear sink does not model binding, saturation or endosomal signaling.
    """
    E=np.asarray(capacities,float);s=np.asarray(cell_sites);U=np.asarray(cell_uptake,float)
    if (E.ndim!=1 or not len(E) or not np.isfinite(E).all() or np.any(E<=0)
            or s.ndim!=1 or not np.issubdtype(s.dtype,np.integer)
            or len(np.unique(s))!=len(s) or np.any(s<0) or np.any(s>=len(E))
            or U.shape!=s.shape or not np.isfinite(U).all() or np.any(U<0)):
        raise ValueError('Positive capacities, unique valid sites and nonnegative per-cell uptake required')
    k=np.asarray(bulk_decay,float)
    if k.ndim==0:k=np.full(len(E),float(k))
    if k.shape!=E.shape or not np.isfinite(k).all() or np.any(k<0):
        raise ValueError('Finite nonnegative extracellular decay required')
    return k+np.bincount(s,weights=U,minlength=len(E))/E


class ExtracellularNetwork(RegulatoryNetwork):
    def __init__(self, conductance, capacities, length_squared, **kwargs):
        g = np.asarray(conductance, float)
        e = np.asarray(capacities, float)
        n = len(e)
        if (e.shape != (n,) or np.any(e <= 0) or not np.isfinite(e).all()
                or g.shape != (n, n) or not np.isfinite(g).all() or np.any(g < 0)
                or not np.allclose(g, g.T, atol=1e-12, rtol=1e-12)
                or np.any(np.diag(g) != 0)):
            raise ValueError('Positive capacities and symmetric nonnegative edges required')
        if not np.isfinite(length_squared) or length_squared < 0:
            raise ValueError('Nonnegative finite transport length squared required')
        super().__init__(np.eye(n), **kwargs)
        self.capacities = e.copy()
        self.conductance = g.copy()
        self.length_squared = float(length_squared)
        self.delta = (g - np.diag(g.sum(1))) / e[:, None]

    def rhs(self, state):
        result = super().rhs(state)
        result[2*self.n:] += self.length_squared / self.tau_f * (self.delta @ state[2*self.n:])
        return result

    def jacobian(self, state):
        result = super().jacobian(state)
        result[2*self.n:, 2*self.n:] += self.length_squared / self.tau_f * self.delta
        return result

    def equilibrium_signal(self, N):
        return np.linalg.solve(np.eye(self.n) - self.length_squared*self.delta, N)

    def reduced_rhs(self, N):
        N = np.asarray(N)
        S = self.equilibrium_signal(N)
        h = (1 + N*N)**2
        return self.alpha*h / (h + (S/self.K)**4) - N

    def linear_stability(self):
        """Uniform-state growth on each generalized extracellular graph mode."""
        e = self.capacities
        K = np.diag(self.conductance.sum(1)) - self.conductance
        laplacian = np.linalg.eigvalsh(K / np.sqrt(e[:, None]*e[None, :]))
        local = RegulatoryNetwork(np.eye(1), alpha=self.alpha, K=self.K,
                                  tau_g=self.tau_g, tau_f=self.tau_f)
        J = local.jacobian(local.uniform())
        growth = []
        for value in laplacian:
            block = J.copy()
            block[2, 2] -= self.length_squared*value/self.tau_f
            growth.append(float(np.linalg.eigvals(block).real.max()))
        return dict(laplacian_eigenvalues=laplacian.tolist(), modal_growth=growth,
                    max_growth=max(growth), unstable_modes=int(np.sum(np.array(growth) > 0)),
                    length_squared=self.length_squared, tau_g=self.tau_g, tau_f=self.tau_f)


class VacantExtracellularNetwork(RegulatoryNetwork):
    """Living N/G cells occupy a subset of persistent extracellular sites.

    State order is N[n], G[n], F[m]. Unoccupied sites retain capacity,
    exchange and (by default) degradation, but no secretion or intracellular
    variables. A site-wise decay vector permits explicit clearance controls.
    """
    def __init__(self, conductance, capacities, length_squared, cell_sites, decay=None,
                 bulk_decay=None, cell_uptake=None, **kwargs):
        field=ExtracellularNetwork(conductance,capacities,length_squared,**kwargs)
        sites=np.asarray(cell_sites)
        if (sites.ndim!=1 or not len(sites) or not np.issubdtype(sites.dtype,np.integer)
                or len(np.unique(sites))!=len(sites) or np.any(sites<0) or np.any(sites>=field.n)):
            raise ValueError('Unique valid extracellular site per living cell required')
        super().__init__(np.eye(len(sites)),**kwargs)
        if self.signal is not None:raise ValueError('Vacant-space assay requires evolving extracellular input')
        self.sites=sites.copy();self.m=field.n
        self.capacities=field.capacities;self.conductance=field.conductance
        self.delta=field.delta;self.length_squared=field.length_squared
        self.receptor=np.eye(self.m)[self.sites]
        if bulk_decay is not None or cell_uptake is not None:
            if decay is not None or bulk_decay is None or cell_uptake is None:
                raise ValueError('Supply bulk decay and cell uptake together, without an aggregate decay override')
            self.decay=clearance_rates(self.capacities,self.sites,bulk_decay,cell_uptake)
        else:
            self.decay=np.ones(self.m) if decay is None else np.asarray(decay,float).copy()
        if self.decay.shape!=(self.m,) or not np.isfinite(self.decay).all() or np.any(self.decay<0):
            raise ValueError('Finite nonnegative extracellular decay per site required')

    def local_state(self,state):
        y=np.asarray(state)
        if y.shape!=(2*self.n+self.m,):raise ValueError('N[n], G[n], F[m] state required')
        return np.r_[y[:2*self.n],self.receptor@y[2*self.n:]]

    def rhs(self,state):
        y=np.asarray(state);N=y[:self.n];F=y[2*self.n:]
        genes=super().rhs(self.local_state(y))[:2*self.n]
        signal=(self.receptor.T@N-self.decay*F+self.length_squared*(self.delta@F))/self.tau_f
        return np.r_[genes,signal]

    def jacobian(self,state):
        local=super().jacobian(self.local_state(state))
        return np.block([[local[:2*self.n,:2*self.n],local[:2*self.n,2*self.n:]@self.receptor],
                         [self.receptor.T/self.tau_f,np.zeros((self.m,self.n)),
                          (-np.diag(self.decay)+self.length_squared*self.delta)/self.tau_f]])

    def uniform(self):
        """Uniform local reference for observation thresholds; not an equilibrium with vacancies."""
        y=super().uniform()
        return np.r_[y[:2*self.n],np.full(self.m,y[0])]

    def progenitors(self,state):
        return super().progenitors(self.local_state(state))

    def equilibrium_signal(self,N):
        return np.linalg.solve(np.diag(self.decay)-self.length_squared*self.delta,self.receptor.T@N)

    def reduced_rhs(self,N):
        N=np.asarray(N);S=self.receptor@self.equilibrium_signal(N);h=(1+N*N)**2
        return self.alpha*h/(h+(S/self.K)**4)-N


def eliminate_vacant_sites(conductance, capacities, length_squared, cell_sites, vacant_decay=0.):
    """Exact *stationary* signal operator on occupied sites (Schur complement).

    Amount-form H = diag(E*d) + ell² K is symmetric. Eliminating vacant F
    yields S F_live = E_live N. With zero vacant decay, S is E_live plus a
    conservative Kron-reduced Laplacian; it adds indirect transport routes.
    This elimination is not exact for finite-time extracellular dynamics.
    Each eliminated component must connect to a degrading occupied site.
    """
    model=VacantExtracellularNetwork(conductance,capacities,length_squared,cell_sites)
    if not np.isfinite(vacant_decay) or vacant_decay<0:
        raise ValueError('Nonnegative finite vacant decay required')
    s=model.sites;v=np.setdiff1d(np.arange(model.m),s)
    d=np.ones(model.m);d[v]=vacant_decay
    K=np.diag(model.conductance.sum(1))-model.conductance
    H=np.diag(model.capacities*d)+model.length_squared*K
    S=H[np.ix_(s,s)].copy()
    if len(v):
        S-=H[np.ix_(s,v)]@np.linalg.solve(H[np.ix_(v,v)],H[np.ix_(v,s)])
    S=(S+S.T)/2
    E=model.capacities[s]
    return dict(operator=S, response=np.linalg.solve(S,np.diag(E)),
                excess_sink=S.sum(1)-E, occupied=s, vacant=v)


def kron_conductance(conductance, cell_sites):
    """Steady transport through zero-sink vacant sites, as effective edges."""
    g=np.asarray(conductance,float);s=np.asarray(cell_sites,int)
    reduced=eliminate_vacant_sites(g,np.ones(len(g)),1.,s,0.)['operator']-np.eye(len(s))
    edges=-reduced;np.fill_diagonal(edges,0.)
    if edges.min(initial=0.) < -1e-12:raise ValueError('Non-conservative reduced network')
    return np.maximum(edges,0.)
