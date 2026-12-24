"""Estimate the frozen capacity of smaller, explicitly dry-relay route sets."""
import json

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

from run import CLOCK, GAPS, HERE, ROOT, SEED, WATER, Strips, base, film, physical, routes


def paths(g, volume, wet, margin, length, width, target, *, zero_only=False):
    """Find a shortest-resistance dry relay from each donor to the fixed recipient."""
    edges = g.edge
    enclosed = margin>=base.MARGIN
    relays = (volume<=1e-12) if zero_only else ~wet
    accessible = relays.copy()
    accessible[target] = True
    use = enclosed & accessible[edges].all(axis=1)
    a, b = edges[use].T
    costs = np.divide(length, width, out=np.full(len(width), np.inf), where=width>0.)
    graph = coo_matrix((costs[use], (a, b)), shape=(len(wet),)*2).tocsr()
    distance, step = dijkstra(graph+graph.T, directed=False, indices=target, return_predecessors=True)
    # Candidate donor edges terminate at dry sites. No route may use a
    # third fixed-pressure wet pocket on its way to the recipient.
    pressure = np.zeros(len(wet))
    pressure[wet] = physical.cap(volume[wet])[2]
    index = {tuple(sorted(e)): i for i, e in enumerate(edges)}
    candidates = {}
    for i in np.flatnonzero(enclosed & (wet[edges].sum(axis=1)==1)):
        a, b = edges[i]
        donor, relay = (a, b) if wet[a] else (b, a)
        if pressure[donor]<=pressure[target] or not np.isfinite(distance[relay]):
            continue
        route = (float((pressure[donor]-pressure[target])/(costs[i]+distance[relay])), i, relay)
        if donor not in candidates or route[0]>candidates[donor][0]:
            candidates[donor] = route
    result = []
    for _, first, relay in sorted(candidates.values(), reverse=True):
        chain = [first]
        while relay!=target:
            parent = step[relay]
            chain.append(index[tuple(sorted((relay, parent)))])
            relay = parent
        assert len(chain)>=2
        result.append(chain)
    return pressure, result


def main():
    _, local, model, geo, _ = base.load()
    local.screen.params(model, geo, physical.ANGLE, .8)
    stream = local.screen.snapshots(geo, SEED)
    source_path = ROOT/"2026-12-04-zygote-pocket-angle-screen"/f"checkpoint_{SEED}.npz"
    out, direct = [], []
    with np.load(source_path) as source:
        for k, row in enumerate(stream):
            t = row["t"]
            if t not in (18., 24.):
                continue
            g = row["g"]
            normals = source[f"{k:03d}:outer_normals"]
            offsets = g.outer_base[0]+g.xyz[0]@normals.T
            scale = physical.RADIUS/(np.cbrt(3.*g.dry_volume/(4.*np.pi))/geo.R0)
            volume = row["fluid"][:, 0]
            wet = (volume>=geo.WET)&(g.clearance(g.radius(volume))>=base.MARGIN)
            target = int(np.argmax(np.where(wet, volume, 0.)))
            for gap in GAPS[1:]:
                gap_um = gap/1000.
                length, width, margin = film.geometry(g, normals, offsets, gap_um/scale)
                pressure, ranked = paths(g, volume, wet, margin, length, width, target)
                strips = Strips(g, geo, normals, offsets, gap)
                wet_edges, mobility, _ = strips.reduce(wet, wet_only=True)
                a, b = wet_edges.T
                flow = mobility*(pressure[a]-pressure[b])
                q = float(flow[b==target].sum()-flow[a==target].sum())
                direct.append(dict(t=t, gap_nm=gap, wet_only_strips=len(wet_edges),
                                   to_leader_by31_pl=q*(31.-t)*WATER/1000.))
                _, zero_routes = paths(g, volume, wet, margin, length, width, target, zero_only=True)
                for zero_only, eligible in ((False, ranked), (True, zero_routes)):
                    for count in sorted({min(n, len(eligible)) for n in (1, 2, 4, 8, 16, 32)}):
                        selected = np.unique([i for chain in eligible[:count] for i in chain]).astype(int)
                        a, b = g.edge[selected].T
                        g_si = width[selected]*gap_um**3/(12.*physical.VISCOSITY*length[selected])
                        adjacency = coo_matrix((g_si, (a, b)), shape=(len(wet),)*2).tocsr()
                        edges, conductance = routes.reduce_routes(adjacency+adjacency.T, np.flatnonzero(wet))
                        left, right = edges.T
                        flow = conductance*(pressure[left]-pressure[right])
                        q = float(flow[right==target].sum()-flow[left==target].sum())
                        inventory = float(np.sum(width[selected]*length[selected])*scale**2*gap_um/1000.)
                        needed = max(0., .8*volume.sum()-volume[target])*WATER/1000.
                        out.append(dict(t=t, gap_nm=gap, zero_only=zero_only, routes=count, shared_strips=len(selected),
                                        inventory_pl=inventory, to_leader_by31_pl=q*(31.-t)*CLOCK/1000.,
                                        redistribution_to80_pl=needed))
    (HERE/"sparse_capacity.json").write_text(json.dumps(out, indent=2)+"\n")
    (HERE/"fixed_wet_only.json").write_text(json.dumps(direct, indent=2)+"\n")


if __name__=="__main__":
    main()
