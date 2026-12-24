"""Live 3D power cells, finite shared contact edges and the outer envelope."""
from dataclasses import dataclass
import importlib.util
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm
from scipy.spatial import HalfspaceIntersection

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from benchmarks import blastocyst_dividing_zygote_cavitation as ref

N0 = ref.ENV_NORMALS
R0 = ref.R0_ENV
EYE = np.eye(3)
VUNIT_FRACTION = .01
THETA = np.pi / 4
CAP_HEIGHT = np.tan(THETA / 2)
CAP_COEFF = np.pi * CAP_HEIGHT * (3 + CAP_HEIGHT**2) / 3
WET = .001
APERTURE = .002
AREA_GATE = 1e-6
GL_X, GL_W = np.polynomial.legendre.leggauss(8)


def load_reference(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


prior = load_reference("development_contact_lenses", HERE.parent / "2026-12-04-zygote-cavity-merger/run.py")


def envelope(strain, water):
    stretch = expm(strain)
    scale = np.cbrt(1. + VUNIT_FRACTION * water)
    normals = N0 @ np.linalg.inv(stretch)
    length = np.linalg.norm(normals, axis=1)
    return normals / length[:, None], R0 * scale / length, scale * stretch


@dataclass
class Contacts:
    cells: np.ndarray
    pairs: list
    xyz: np.ndarray
    normals: np.ndarray
    areas: np.ndarray
    rim: np.ndarray
    edge: np.ndarray
    length: np.ndarray
    z: np.ndarray
    d: np.ndarray
    outer_base: np.ndarray
    outer_slope: np.ndarray
    dry_volume: float

    def radius(self, v):
        return np.cbrt(v * VUNIT_FRACTION * self.dry_volume / CAP_COEFF)

    def clearance(self, r):
        return np.min(self.outer_base - self.outer_slope * r[:, None], axis=1)

    def apertures(self, v):
        r = self.radius(v)
        if not len(self.edge):
            return np.zeros(0), np.zeros(0), np.zeros(0)
        a, b = self.edge.T
        radii = r[self.edge]
        reaches = radii > self.d
        half = np.sqrt(np.maximum(0., radii**2 - self.d**2))
        low = np.maximum(0., np.max(self.z - half, axis=1))
        high = np.minimum(self.length, np.min(self.z + half, axis=1))
        widths = np.where(reaches.all(axis=1) & (v[a] >= WET) & (v[b] >= WET), np.maximum(0., high - low), 0.)
        area = np.zeros(len(self.edge))
        mobility = np.zeros_like(area)
        ix = np.flatnonzero(widths > 0.)
        if len(ix):
            x = low[ix, None] + widths[ix, None] * (1 + GL_X) / 2
            rr = radii[ix]
            sphere = rr * (1 + CAP_HEIGHT**2) / (2 * CAP_HEIGHT)
            shift = sphere - CAP_HEIGHT * rr
            radial = (x[:, None, :] - self.z[ix, :, None])**2 + self.d[ix, :, None]**2
            h = 2 * np.maximum(0., np.sqrt(np.maximum(0., sphere[:, :, None]**2 - radial)) - shift[:, :, None])
            h1, h2 = (h**3).transpose(1, 0, 2)
            area[ix] = widths[ix] / 2 * (np.minimum(h[:, 0], h[:, 1]) @ GL_W)
            # 0.01 high and 0.02 wide gives the neck pilot's conductance 0.08.
            mobility[ix] = 8.e6 * widths[ix] / 2 * ((h1 * h2 / np.maximum(h1 + h2, 1e-99)) @ GL_W)
        return widths, area, mobility


def extract(sites, fit, bounds, addrs, dry_volume):
    normals_env, offsets_env = bounds
    env_offsets = offsets_env / R0
    w = fit["weights"] / R0**2
    s = sites / R0
    names = {}
    edges = {}
    for i in range(len(s)):
        nb = np.delete(np.arange(len(s)), i)
        delta = s[nb] - s[i]
        lengths = np.linalg.norm(delta, axis=1)
        normals = delta / lengths[:, None]
        off = (np.sum(s[nb]**2, axis=1) - s[i] @ s[i] - w[nb] + w[i]) / (2 * lengths)
        A = np.vstack((normals, normals_env))
        b = np.r_[off, env_offsets]
        verts = HalfspaceIntersection(np.column_stack((A, -b)), fit["hints"][i] / R0).intersections
        on = abs(verts @ normals.T - off) < 2e-8
        keep = np.flatnonzero(fit["areas"][i, nb] > 1e-5)
        for kj, j in enumerate(keep):
            pair = tuple(sorted((i, int(nb[j]))))
            if i < nb[j]:
                center, area = prior.section_polygon(verts[on[:, j]], normals[j])
                np.testing.assert_allclose(area, fit["areas"][pair] / R0**2, atol=1e-7)
                names[pair] = (center, normals[j], area)
            for k in keep[kj + 1:]:
                segment = verts[on[:, j] & on[:, k]]
                if len(segment) != 2 or np.linalg.norm(segment[1] - segment[0]) < 1e-8:
                    continue
                pair2 = tuple(sorted((i, int(nb[k]))))
                edges[tuple(sorted((pair, pair2)))] = segment
    ordered = sorted(names)
    if not ordered:
        raise ValueError("Missing developed contacts")
    index = {pair: idx for idx, pair in enumerate(ordered)}
    xyz, normal, areas = map(np.asarray, zip(*(names[key] for key in ordered)))
    ee = np.array([(index[a], index[b]) for a, b in edges], dtype=int).reshape(-1, 2)
    if len(ee):
        a, b = np.array(list(edges.values())).transpose(1, 0, 2)
        delta = b - a
        length = np.linalg.norm(delta, axis=1)
        direction = delta / length[:, None]
        offset = xyz[ee] - a[:, None, :]
        z = np.sum(offset * direction[:, None, :], axis=2)
        d = np.linalg.norm(offset - z[:, :, None] * direction[:, None, :], axis=2)
    else:
        length, z, d = np.zeros(0), np.zeros((0, 2)), np.zeros((0, 2))
    cos = abs(normal @ normals_env.T)
    sphere = (1 + CAP_HEIGHT**2) / (2 * CAP_HEIGHT)
    shift = sphere - CAP_HEIGHT
    cap_slope = np.where(cos >= shift / sphere, sphere - shift * cos, np.sqrt(np.maximum(0., 1 - cos**2)))
    cells = np.array(ordered)
    pairs = [tuple(sorted((addrs[i], addrs[j]))) for i, j in ordered]
    return Contacts(cells, pairs, xyz, normal, areas, (fit["walls"][cells] > 1e-7).all(axis=1),
                    ee, length, z, d, env_offsets - xyz @ normals_env.T, cap_slope, dry_volume)


def remap(source, dest, values):
    if source is None:
        return np.zeros((len(dest.pairs), 2)), np.zeros(2)
    result = np.zeros((len(dest.pairs), 2))
    lost = np.zeros(2)
    new = {pair: k for k, pair in enumerate(dest.pairs)}
    for k, (a, b) in enumerate(source.pairs):
        if not np.any(abs(values[k]) > 0):
            continue
        j = new.get((a, b))
        if j is None:
            candidates = [idx for idx, (c, d) in enumerate(dest.pairs)
                          if (c.startswith(a) and d.startswith(b)) or (c.startswith(b) and d.startswith(a))]
            if not candidates:
                lost += values[k]
                continue
            j = min(candidates, key=lambda idx: np.linalg.norm(source.xyz[k] - dest.xyz[idx]))
        result[j] += values[k]
    np.testing.assert_allclose(values.sum(axis=0), result.sum(axis=0) + lost, atol=1e-12, rtol=1e-12)
    return result, lost
