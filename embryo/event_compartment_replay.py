"""Offline compartment replay with separately recorded pre/post-division graphs.

Keep the qualified amount law and conservative volume anchors. Graph interpolation
never crosses a division: the active IDs select its left or right graph limit.
"""
import numpy as np
from .compartment_replay import CompartmentReplay
from .population_assays import conductance


class EventCompartmentReplay(CompartmentReplay):
    @staticmethod
    def interpolate_graph(t, times, graphs):
        """Convex linear interpolation, including exact one-sided event limits.

        The algebraically equivalent slope form can subtract past zero at an
        endpoint where an edge vanishes. Weight nonnegative endpoints instead;
        do not clip conductances or admit extrapolation beyond time roundoff.
        """
        tolerance = 8*np.finfo(float).eps*max(1., abs(times[0]), abs(times[-1]))
        if not np.isfinite(t) or t < times[0]-tolerance or t > times[-1]+tolerance:
            raise ValueError('Graph extrapolation is not supported')
        t = min(max(t, times[0]), times[-1])
        i = int(np.clip(np.searchsorted(times, t, side='right')-1, 0, len(times)-2))
        weight = (t-times[i])/(times[i+1]-times[i])
        return (1-weight)*graphs[i]+weight*graphs[i+1]

    def __init__(self, rows, events, sides, duration, stride=1, frozen=False):
        if stride not in (1, 2, 4):
            raise ValueError('Supported snapshot strides are 1, 2 and 4')
        window = [r for r in rows if r['time']-rows[0]['time'] <= duration+1e-9]
        selected = window[::stride]
        if selected[-1] is not window[-1]:
            selected.append(window[-1])
        super().__init__(selected, events, duration, frozen=frozen)
        if len(sides) != len(self.events):
            raise ValueError('Both graph limits required for every division')
        self.epochs = {}
        boundaries = np.r_[0., self.event_times, duration]
        active = self.initial_ids.copy()
        for event, side in zip(self.events, sides):
            if event['parent'] != side['parent'] or event['time'] != side['time']:
                raise ValueError('Event/graph identity mismatch')
            for name in ('before', 'after'):
                row = side[name]
                if row['time'] != event['time'] or row['ids'] != event['ids_'+name]:
                    raise ValueError('Graph limit has incorrect time or cell order')
                np.testing.assert_array_equal(row['volumes'], event['volumes_'+name])
                conductance(row['delta'], row['volumes'])
        for k, (lo, hi) in enumerate(zip(boundaries[:-1], boundaries[1:])):
            first = selected[0] if k == 0 else sides[k-1]['after']
            last = selected[-1] if k == len(sides) else sides[k]['before']
            local = [first]+[r for r in selected if lo+1e-9 < r['time']-self.origin < hi-1e-9]+[last]
            if any(r['ids'] != active for r in local):
                raise ValueError('An interpolation epoch crosses an unrecorded event')
            times = np.array([r['time']-self.origin for r in local])
            if np.any(np.diff(times) <= 0):
                raise ValueError('Distinct ordered graph observations required')
            graphs = np.array([conductance(r['delta'], r['volumes']) for r in local])
            self.epochs[tuple(active)] = (times, graphs)
            if k < len(self.events):
                active = self.events[k]['ids_after']
        self.knots = np.unique(np.r_[self.knots, *[a[0] for a in self.epochs.values()]])

    def geometry(self, t, ids):
        v, g, dv = super().geometry(t, ids)
        if not self.frozen:
            if tuple(ids) not in self.epochs:
                raise ValueError('Unknown active-cell epoch')
            times, graphs = self.epochs[tuple(ids)]
            g = self.interpolate_graph(t, times, graphs)
        return v, g, dv
