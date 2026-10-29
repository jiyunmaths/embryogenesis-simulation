"""Offline one-generation geometry reconstruction for conservative compartments.

Future daughter fractions define a common extensive-coordinate basis. This is
an explicit interpolation proxy, not a forward geometry/transport closure.
"""
import numpy as np

from .extracellular_amount import AmountRegulatoryNetwork, transfer_amount
from .population_assays import conductance


class CompartmentReplay:
    def __init__(self, rows, events, duration, stride=1, frozen=False):
        if stride not in (1, 2) or duration <= 0:
            raise ValueError('Positive window and declared snapshot stride required')
        self.origin = float(rows[0]['time'])
        self.duration = float(duration)
        self.initial_ids = list(rows[0]['ids'])
        self.events = [e for e in events if 0 < e['time']-self.origin <= duration]
        if len(self.events) != len(self.initial_ids):
            raise ValueError('Replay requires exactly one division per initial cell')
        self.children, self.fractions = {}, {}
        for e in self.events:
            mother = e['parent']
            if mother not in self.initial_ids or mother in self.children:
                raise ValueError('Not a single generation')
            i = e['ids_before'].index(mother)
            ids = e['children']
            if len(ids) != 2:
                raise ValueError('Binary division required')
            v = np.asarray(e['volumes_after'])[[e['ids_after'].index(j) for j in ids]]
            f = v / v.sum()
            if np.any(f <= 0) or abs(float(e['actual_fraction'])-f[0]) > 1e-12:
                raise ValueError('Invalid daughter fractions')
            self.children[mother], self.fractions[mother] = ids, f
        self.leaves = [j for m in self.initial_ids for j in self.children[m]]
        if len(set(self.leaves)) != len(self.leaves) or set(self.leaves) & set(self.initial_ids):
            raise ValueError('Unique disjoint daughter IDs required')
        self.event_times = np.array([e['time']-self.origin for e in self.events])
        if np.any(np.diff(self.event_times) <= 0):
            raise ValueError('Strictly ordered division times required')
        ids = self.initial_ids.copy()
        self.volume_adjustment = 0.
        for e in self.events:
            if ids != e['ids_before']:
                raise ValueError('Event lineage ordering mismatch')
            T = self.event_transfer(e)
            vnew = T @ np.asarray(e['volumes_before'])
            self.volume_adjustment = max(self.volume_adjustment,
                float(np.max(abs(vnew / np.asarray(e['volumes_after'])-1))))
            ids = e['ids_after']
        window = [r for r in rows if r['time']-self.origin <= duration+1e-9]
        if abs(window[-1]['time']-self.origin-duration) > 1e-9:
            raise ValueError('Missing endpoint geometry')
        selected = window[::stride]
        if selected[-1] is not window[-1]:
            selected.append(window[-1])
        self.graph_times = np.array([r['time']-self.origin for r in selected])
        self.graphs = []
        anchors = {}
        for r in selected:
            t = r['time']-self.origin
            L, _ = self.maps(r['ids'])
            g = conductance(r['delta'], r['volumes'])
            self.graphs.append(L @ g @ L.T)
            anchors[t] = L @ np.asarray(r['volumes'])
        for e, t in zip(self.events, self.event_times):
            L, _ = self.maps(e['ids_before'])
            anchors[t] = L @ np.asarray(e['volumes_before'])
        self.graphs = np.array(self.graphs)
        self.volume_times = np.array(sorted(anchors))
        self.volumes = np.array([anchors[t] for t in self.volume_times])
        if np.any(self.volumes <= 0):
            raise ValueError('Positive reconstructed leaf volumes required')
        self.frozen = bool(frozen)
        self.knots = np.unique(np.r_[self.graph_times, self.volume_times, self.event_times])

    def maps(self, ids):
        """L partitions extensive values; C aggregates to currently living cells."""
        L = np.zeros((len(self.leaves), len(ids)))
        for k, cell in enumerate(ids):
            if cell in self.children:
                for child, f in zip(self.children[cell], self.fractions[cell]):
                    L[self.leaves.index(child), k] = f
            elif cell in self.leaves:
                L[self.leaves.index(cell), k] = 1.
            else:
                raise ValueError('Unknown cell')
        C = (L > 0).astype(float).T
        if not np.all(C.sum(0) == 1) or not np.allclose(L.sum(0), 1, atol=1e-14, rtol=0):
            raise ValueError('Active cells must partition the descendant labels')
        return L, C

    def event_transfer(self, event):
        before, after = event['ids_before'], event['ids_after']
        T = np.zeros((len(after), len(before)))
        for k, cell in enumerate(before):
            if cell == event['parent']:
                for child, f in zip(event['children'], self.fractions[cell]):
                    T[after.index(child), k] = f
            else:
                T[after.index(cell), k] = 1.
        return T

    @staticmethod
    def interpolate(t, times, values):
        if t < times[0]-1e-9 or t > times[-1]+1e-9:
            raise ValueError('Extrapolation is not supported')
        i = int(np.clip(np.searchsorted(times, t, side='right')-1, 0, len(times)-2))
        rate = (values[i+1]-values[i])/(times[i+1]-times[i])
        return values[i]+(t-times[i])*rate, rate

    def geometry(self, t, ids):
        _, C = self.maps(ids)
        if self.frozen:
            v, dv, g = self.volumes[0], np.zeros_like(self.volumes[0]), self.graphs[0]
        else:
            v, dv = self.interpolate(t, self.volume_times, self.volumes)
            g, _ = self.interpolate(t, self.graph_times, self.graphs)
        g = C @ g @ C.T
        np.fill_diagonal(g, 0.)
        return C @ v, g, C @ dv

    def model(self, t, ids, config, length_squared):
        v, g, _ = self.geometry(t, ids)
        _, C = self.maps(ids)
        q = config['eta']*(C @ self.volumes[0])
        return AmountRegulatoryNetwork(v, config['eta']*v, g, np.arange(len(ids)),
            q, (1-config['theta'])*q, config['theta'], length_squared,
            **{k:config[k] for k in ('alpha','K','tau_g','tau_f')})

    def split(self, amounts, event):
        T = self.event_transfer(event)
        return np.concatenate([transfer_amount(a, T) for a in np.asarray(amounts).reshape(3,-1)])

    def leaf_concentrations(self, amounts, t, ids, config, length_squared):
        _, C = self.maps(ids)
        y = self.model(t, ids, config, length_squared).concentrations(amounts).reshape(3,-1)
        return y @ C
