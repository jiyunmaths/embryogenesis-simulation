"""Live cavity model: zygote-to-64-cell development with contact-pocket hydraulics.

One module in place of the chain of archived study layers that ran the 5 Dec 2026
persistent-compartment reference (history 1314, ``dt = 0.5``)::

    zygote-closed-loop (development driver, geometry, contacts)
    -> moving-pocket-neck / pocket-pressure-opening / zygote-pocket-angle-screen (driver, cap angle)
    -> zygote-merger-neck (finite slit section and storage reconstruction)
    -> all-pocket-necks + early-pocket-necks (elastic necks on every wet edge)
    -> parallel-physical-drainage (exchange law, contact-loss remap)
    -> sparse-film-drainage / unsupported-film-drainage (charged films, eight ranked routes)
    -> donor-only-replenishment / fixed-contact-donor-supply (external donor water)
    -> volume-constrained-slits / moving-constrained-donor-supply (feasible slit projection)
    -> persistent-cavity-compartments (compartments that outlive their contact)

With :meth:`LiveCavityParams.archived` the run reproduces the archived reference
output exactly (keys ``snapshots, tail, final_bulk, liquid_end, externally_added,
native_budget``); see ``reviews/2026-12-06-claude-live-cavity-reproduction.py``.
Arithmetic is kept in the archived operation order on purpose: the developmental
path is sensitive to last-bit differences.

Units (archived values)
-----------------------
* geometry unit: contact geometry is normalized by the envelope radius ``R0``;
  one geometry unit is ``LiveCavityParams.length_um_per_unit(dry_volume)``
  micrometres (about 40 µm for the 40 µm dry radius).
* water unit: ``water_fraction * (4/3) pi dry_radius^3`` = 0.01 dry volume = 2.68 pL.
* time unit: 400 s.
* native pressure unit: 50 Pa (membrane flux, native slit force, cell traction).
* film pressures (Laplace heads, wall loads) are in Pa; wall tension 0.5 mN/m.

The water flux through a pocket wall is proportional to
``(osmotic_pa / pressure_unit_pa) * (c - 1) - p`` with ``c`` the salt concentration
relative to the bath and ``p`` in 50 Pa units. Archived: 50 Pa per unit excess.
"""
from __future__ import annotations

from contextlib import contextmanager
from dataclasses import asdict, dataclass, field, replace
from functools import lru_cache
import hashlib
from math import expm1
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import brentq, root
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.sparse.linalg import splu, spsolve
from scipy.spatial import ConvexHull, HalfspaceIntersection
from scipy.spatial.distance import cdist

from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo.extracellular_amount import AmountRegulatoryNetwork, transfer_amount
from embryo import lens_hydraulics as lens

# --------------------------------------------------------------------------------------
# Parameters
# --------------------------------------------------------------------------------------

#: Bath osmotic pressure per unit concentration excess under van 't Hoff at 37 °C for a
#: 250-290 mOsm medium (reviews/2026-12-05-claude-pressure-scale-calibration.md).
CALIBRATED_OSMOTIC_PA = 0.70e6

#: Parameters the calibration note says must be re-derived before the calibrated osmotic
#: coefficient is used for cavity studies. Switching ``osmotic_pa`` alone is not a model.
RETUNE_WITH_CALIBRATED_OSMOSIS = (
    "salt pump and leak (pump_rate, pump_gain): steady luminal excess 0.1-0.3%, not 100-360%",
    "water permeability (membrane_permeability): pocket growth at kPa heads",
    "compliance term (compliance, 1.5 per water unit ~ 75 Pa): physical origin or drop",
    "envelope term (envelope_stiffness, 30 per unit ~ 1.5 kPa): re-derive from TE/zona mechanics",
    "junction opening thresholds (neck_resistance, film load, film entry): re-derive from adhesion",
    "inter-pocket osmotic differences become comparable to Laplace differences",
)


@dataclass(frozen=True)
class LiveCavityParams:
    """All switches and constants of the live cavity model, with physical units."""

    # -- run ------------------------------------------------------------------------
    seed: int = 1314
    dt: float = .5                       # model time units (400 s each) per outer step
    end: float = 48.                     # model time units
    hydraulic_fraction: float = .01      # hydraulic substep = dt * this
    activate: float = 18.                # time at which the 35 degree cap and necks switch on
    cue: float = 1e-4                    # first-cleavage water bias (zygote fluctuation)
    grn_clock: tuple | None = None       # (method, rtol, atol); None = archived choice by dt
    slit_intervals: int | None = None    # slit grid intervals; None = archived choice by dt

    # -- physical scales --------------------------------------------------------------
    dry_radius_um: float = 40.           # dry embryo radius
    water_fraction: float = .01          # model water unit / dry volume  (2.68 pL at 40 µm)
    time_unit_s: float = 400.            # seconds per model time unit
    pressure_unit_pa: float = 50.        # native pressure unit
    wall_tension_mN_m: float = .5        # pocket wall tension
    viscosity_pa_s: float = .001         # luminal fluid viscosity
    early_angle_deg: float = 45.         # contact cap angle before ``activate``
    cap_angle_deg: float = 35.           # contact cap angle from ``activate``
    film_entry_um: float = .005          # 5 nm capture/entry aperture of a film

    # -- osmosis and membrane exchange (native units) ----------------------------------
    osmotic_pa: float = 50.              # Pa per unit luminal concentration excess
    membrane_permeability: float = .8    # wall water exchange coefficient
    pump_rate: float = .18               # salt pump coefficient
    pump_gain: float = 1.10              # sealed-donor salt pump gain

    # -- native pocket pressure driver (``pressure_law='local'``, 50 Pa units) ---------
    pressure_law: str = "local"          # 'local' (archived) or 'continuous'
    pressure_offset: float = .25
    compliance: float = 1.5              # per water unit
    gamma_reference: float = 45.         # curvature coefficient prefactor
    identity_tension: float = .22        # tension modulation by identity contrast rho
    envelope_stiffness: float = 30.      # per unit water above envelope_slack
    envelope_slack: float = .8           # water units
    # "spring": the archived term above.  "shell": Laplace pressure of the embryo's outer surface, whose
    # tension rises with areal strain as the cavity expands the embryo
    # (reviews/2026-12-06-claude-envelope-term-derivation.md).
    envelope_law: str = "spring"
    envelope_tension_pa_um: float = 400.          # outer surface tension at zero cavity volume (0.4 mN/m)
    envelope_area_modulus_pa_um: float = 40000.   # effective area modulus of the outer shell (40 mN/m)

    # -- elastic necks and films -------------------------------------------------------
    film_load_factor: float = 1.         # contact load scale on film walls
    route_cap: int = 8                   # number of ranked film routes

    # -- test scaffolding ---------------------------------------------------------------
    external_donor_supply: bool = False  # unlimited donor-only water source
    donor_fraction: float = 1.           # fraction of realized film export replaced
    donor_maintenance: bool = True       # also replace native donor export
    persistent_compartments: bool = False  # wet pockets outlive their contact
    adaptive_film_routes: bool = False   # eight ranked, re-chosen film routes
    fixture_dir: str | None = None       # save infeasible-slit fixtures here (archived diag)

    # -- lens-law water model (``hydraulic_model='lens'``; embryo/lens_hydraulics.py) -------
    hydraulic_model: str = "archived"    # 'archived' (water + salt, necks, films) or 'lens'
    gap_nm: float = 50.                  # intercellular gap carrying water between contacts
    membrane_lp_um_s_pa: float = .9e-6   # measured embryo membrane permeability at 37 C
    pump_stall_pa: float = 1990.         # pressure the pump can hold (j_s / (c0 L_p))
    pump_ramp_s: float = 3600.           # pump rises linearly from ``activate`` over this time
    pump_capacity_um3_s: float = 0.      # most water the embryo's ion supply can bring in (0 = no limit)
    pump_gate: str = "polar"             # 'polar', 'uniform' or 'supply'
    junction_barrier: float = 1.         # factor on the opening pressure of outer-outer contacts
    seed_radius_um: float = 1.           # median seed radius
    seed_spread: float = 0.              # log-normal spread of seed radius between contacts
    lens_rtol: float = 1e-8
    # Pocket bodies (embryo/pocket_body.py): a lens whose radius reaches this fraction of its
    # contact's radius, or whose contact is lost, becomes a power-diagram compartment.
    body_fraction: float | None = None   # None = no bodies
    body_close_fraction: float = .5      # a body closes below this fraction of its volume at promotion
    body_merge_area_um2: float = 1.      # two bodies sharing a face larger than this merge
    body_pressure_law: str = "blend"     # "blend": lens coefficient at promotion, sphere as the body grows; "lens"
    body_blend_power: float = 1.         # see lens_hydraulics.rounding
    # Exploratory mechanics options for a pocket body (all neutral by default):
    body_outer_face: float = 1.          # factor on the tension of a body's faces with outer cells
    body_inner_cohesion: float = 1.      # factor on the tension of contacts between two inner cells
    body_enclosed: bool = True           # False: a body may lie on the embryo surface
    # Factor on the ligand capacity that pocket water adds to the cells facing it (1 = archived behaviour;
    # 0 = the cavity moves cells but holds no ligand).
    cavity_ligand_capacity: float = 1.
    # "compartment" (default since 7 Dec 2026, user decision after blastocyst-cavity-ligand-compartment-v1): each
    # pocket body is its own extracellular ligand site (capacity = its water), exchanging with the cells facing it
    # through the cell-cell conductance law (face area over site distance); cells keep their own capacity; lens
    # water before promotion holds no ligand.  "capacity": the archived rule above, which makes the cavity a
    # ligand sink; every pocket-body study registered up to blastocyst-cavity-identity-v1 ran with it.
    # Only models with pocket bodies read this switch.
    cavity_ligand: str = "compartment"
    cavity_ligand_decay: float = 0.      # bulk ligand decay in a cavity compartment, as a fraction of the tissue's
    # Share of a cell's ligand secretion that goes into a cavity compartment: this factor times the fraction of
    # the cell's surface that faces the cavity, at most all of it (0: cells secrete only to their own site;
    # 1: secretion spread evenly over the cell surface; above 1: directed at the cavity).
    cavity_secretion: float = 0.
    cavity_exchange: float = 1.          # factor on the ligand conductance between a cell and a cavity compartment
    # Share of a cell's ligand reading taken from a cavity compartment instead of its own site: this factor
    # times the fraction of the cell's surface that faces the cavity, at most all of it (0: cells read only their
    # own site; 1: receptors spread evenly over the surface; above 1: receptors gathered on the cavity face).
    cavity_sensing: float = 0.
    cavity_uptake: bool = True           # receptor uptake follows the reading (False: cells read the cavity but take nothing from it)
    # Link switches for coupled-objective studies (both neutral by default).
    # False: fates do not act on mechanics or water (the identity contrast is zero in pocket tension, cell-cell
    # tension and traction); fates are still computed and recorded.
    identity_feedback: bool = True
    # Factor on the ligand conductance between cells (0: no ligand passes between cells directly; large: the
    # ligand is well mixed, so position no longer matters).  Cavity compartments use ``cavity_exchange``.
    ligand_exchange: float = 1.
    # "seal": the conductance between cells is also multiplied by the seal factor (0 until the outer ring of
    # junctions is continuous, then 1), so cells exchange ligand only once the embryo is sealed.
    ligand_exchange_gate: str = "none"
    # Ligand lost to the medium through the unsealed outer surface: a cell site's bulk decay is multiplied by
    # 1 + ligand_leak * (1 - seal factor) * (free outer area / whole surface of the cell).  0: none.
    ligand_leak: float = 0.
    gene_time_scale: float = 1.          # factor on the gene time constant tau_g (above 1: slower genes)
    gene_rate_scale: float = 1.          # uniform factor on the N and G rates (below 1: slower circuit,
                                         # extracellular ligand and the division clock unchanged)
    # Timed changes to the ligand level the genes read (pocket-body model, compartment rule only): windows
    # (start, stop, gain, offset).  For a step starting in [start, stop) every cell reads gain * level + offset;
    # uptake, secretion and transport are untouched.  gain 0: signalling blocked; offset > 0: ligand supplied
    # from outside at a fixed level.  Windows must not overlap.
    signal_treatment: tuple = ()
    # signal_treatment_cells: addresses; when given, the treatment acts only on these cells and their descendants.
    signal_treatment_cells: tuple = ()
    # signal_replay: (address, step end time, level) entries; on that step the named cell reads this ligand level
    # in place of its own surroundings (its commitment memory still adds).  Used to replay a control run's input.
    signal_replay: tuple = ()
    # Commitment memory (pocket-body model, compartment rule only).  Each cell carries a memory M in [0, 1] that
    # relaxes with time constant commit_time toward G^4 / (commit_threshold^4 + G^4), G its GATA6 level; daughters
    # inherit it.  The genes read gain * level + offset + commit_strength * M, so the memory acts downstream of
    # any signal treatment.  M is updated once per step, after the gene step.  commit_strength 0: off.
    commit_strength: float = 0.
    commit_time: float = 4.
    commit_threshold: float = 1.
    # commit_spread: each cell's memory time is commit_time * exp(commit_spread * z), z a standard normal deviate
    # fixed by the history seed and the cell's address (a daughter draws its own).  0: all cells alike.
    commit_spread: float = 0.
    # commit_lock_nanog: threshold K of a second memory L relaxing toward N^8 / (K^8 + N^8) at the same per-cell
    # rate; a cell reads (gain * level + offset) * (1 - L), i.e. a committed NANOG cell stops reading ligand.  0: off.
    commit_lock_nanog: float = 0.
    # commit_dilution: fraction of the commitment memory lost at division (each daughter starts with
    # (1 - commit_dilution) of the mother's value; 0.5 halves it, 1 resets it).  0 (default): inherited whole.
    commit_dilution: float = 0.
    # extra_division_rounds: division rounds after the 64-cell stage (1: to 128 cells by about t = 25).  0: stop at 64.
    extra_division_rounds: int = 0
    # gradient_device: torch device ('cuda:0', 'cpu') for the batched energy gradient of embryo/power_cell_batch.py.
    # '' (default): the reference Qhull gradient.  The batched gradient agrees to about 1e-8, not bitwise.
    gradient_device: str = ''

    @classmethod
    def archived(cls, **changes):
        """Reproduces the archived 5 Dec reference run exactly."""
        return replace(cls(external_donor_supply=True, persistent_compartments=True,
                           adaptive_film_routes=True), **changes)

    @classmethod
    def physical(cls, **changes):
        """Test scaffolding off. Constitutive values remain archived until retuned."""
        return replace(cls(), **changes)

    @classmethod
    def lens(cls, **changes):
        """Lens-law water model on the live geometry, test scaffolding off."""
        return replace(cls(hydraulic_model="lens"), **changes)

    def calibrated(self):
        """Same parameters with the 0.70 MPa osmotic coefficient. Untuned: see
        ``RETUNE_WITH_CALIBRATED_OSMOSIS`` before using it for cavity studies."""
        return replace(self, osmotic_pa=CALIBRATED_OSMOTIC_PA)

    # -- conversions (archived operation order) ---------------------------------------
    @property
    def water_um3(self):
        """Volume of one model water unit in µm³ (= fL)."""
        return self.water_fraction*4.*np.pi*self.dry_radius_um**3/3.

    @property
    def water_pl(self):
        return self.water_um3/1000.

    @property
    def tension_pa_um(self):
        return 1000.*self.wall_tension_mN_m

    def cap_coefficient(self, angle):
        slope = np.tan(np.deg2rad(angle)/2)
        return np.pi*slope*(3.+slope*slope)/3.

    @property
    def laplace_pa(self):
        """Laplace pressure coefficient (Pa per water unit^-1/3) at the cap angle."""
        angle = self.cap_angle_deg
        native = (2.*1000.*self.wall_tension_mN_m*np.sin(np.deg2rad(angle))
                  *np.cbrt(self.cap_coefficient(angle)/self.water_um3)/self.pressure_unit_pa)
        return self.pressure_unit_pa*native

    @property
    def osmotic_ratio(self):
        return self.osmotic_pa/self.pressure_unit_pa

    def length_um_per_unit(self, dry_volume):
        """Micrometres per normalized geometry unit."""
        return self.dry_radius_um/(np.cbrt(3.*dry_volume/(4.*np.pi))/R0)


# --------------------------------------------------------------------------------------
# Fixed constants of the archived geometry and solvers
# --------------------------------------------------------------------------------------

N0 = ref.ENV_NORMALS
def shell_pressure(water_um3, dry_radius_um, tension_pa_um, modulus_pa_um):
    """Laplace pressure (Pa) of the embryo's outer surface after ``water_um3`` of cavity water has expanded it.

    Radius R = R_dry (1 + f)^(1/3) with f the water over the dry volume; surface tension
    T = T0 + K ((R / R_dry)^2 - 1); pressure 2 T / R.
    """
    stretch = np.cbrt(1.+water_um3/(4.*np.pi*dry_radius_um**3/3.))
    return 2.*(tension_pa_um+modulus_pa_um*(stretch**2-1.))/(dry_radius_um*stretch)


R0 = ref.R0_ENV
EYE = np.eye(3)
VUNIT_FRACTION = .01
WET = .001                   # reporting and retention cutoff (water units)
APERTURE = .002
AREA_GATE = 1e-6
GL_X, GL_W = np.polynomial.legendre.leggauss(8)
FILM = .025                  # concentration regularization (water units)
CFG = ref.REG_CFG
DONOR_RELAX = 1.5
COARSE = .5

# elastic neck (all-pocket-necks / neck_network)
COMPLIANCE = .04
RESISTANCE, RELAXATION, DECAY = .02, .25, .02
SPATIAL_HALF_SPAN = .06
WIDTH, AREA, MARGIN = .002, 1e-6, .01
TOL = 1e-11
PROJECTION_ITERATIONS = 12

# finite slit (zygote-merger-neck)
LENGTH = .02
REF_WIDTH, REF_GAP = .02, .01
G_SCALE = .08 / (REF_WIDTH * REF_GAP**3 / 2)
GAUSS = np.array([-.7745966692414834, 0., .7745966692414834])
WEIGHTS = np.array([5., 8., 5.]) / 18

RECORD_START = 18.
TAIL_START = 31.


# --------------------------------------------------------------------------------------
# Contact geometry
# --------------------------------------------------------------------------------------

class CapShape:
    """Shared, switchable contact-cap angle (the archived module globals)."""

    def __init__(self):
        self.theta = np.pi / 4
        self.height = np.tan(self.theta / 2)
        self.coeff = np.pi * self.height * (3 + self.height**2) / 3

    def set_angle(self, angle):
        self.theta = np.deg2rad(angle)
        self.height = np.tan(self.theta / 2)
        u = self.height
        self.coeff = np.pi*u*(3 + u*u) / 3.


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
    cap: CapShape = field(repr=False, default=None)

    def radius(self, v):
        return np.cbrt(v * VUNIT_FRACTION * self.dry_volume / self.cap.coeff)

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
            cap = self.cap.height
            x = low[ix, None] + widths[ix, None] * (1 + GL_X) / 2
            rr = radii[ix]
            sphere = rr * (1 + cap**2) / (2 * cap)
            shift = sphere - cap * rr
            radial = (x[:, None, :] - self.z[ix, :, None])**2 + self.d[ix, :, None]**2
            h = 2 * np.maximum(0., np.sqrt(np.maximum(0., sphere[:, :, None]**2 - radial)) - shift[:, :, None])
            h1, h2 = (h**3).transpose(1, 0, 2)
            area[ix] = widths[ix] / 2 * (np.minimum(h[:, 0], h[:, 1]) @ GL_W)
            mobility[ix] = 8.e6 * widths[ix] / 2 * ((h1 * h2 / np.maximum(h1 + h2, 1e-99)) @ GL_W)
        return widths, area, mobility


def cap_slope(cos, height):
    sphere = (1 + height**2) / (2 * height)
    shift = sphere - height
    return np.where(cos >= shift / sphere, sphere - shift * cos, np.sqrt(np.maximum(0., 1 - cos**2)))


def envelope(strain, water):
    stretch = expm(strain)
    scale = np.cbrt(1. + VUNIT_FRACTION * water)
    normals = N0 @ np.linalg.inv(stretch)
    length = np.linalg.norm(normals, axis=1)
    return normals / length[:, None], R0 * scale / length, scale * stretch


def section_polygon(vertices, normal):
    center = vertices.mean(axis=0)
    u = vertices[0] - center
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    centered = vertices - center
    boundary = vertices[ConvexHull(np.column_stack((centered @ u, centered @ v))).vertices]
    nxt = np.roll(boundary, -1, axis=0)
    weights = np.linalg.norm(np.cross(boundary - center, nxt - center), axis=1) / 2
    centroid = np.average((boundary + nxt + center) / 3, weights=weights, axis=0)
    return centroid, weights.sum()


def extract(sites, fit, bounds, addrs, dry_volume, cap):
    """Contact faces (pockets) and shared contact edges of the current power cells."""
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
                center, area = section_polygon(verts[on[:, j]], normals[j])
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
    slope = cap_slope(abs(normal @ normals_env.T), cap.height)
    cells = np.array(ordered)
    pairs = [tuple(sorted((addrs[i], addrs[j]))) for i, j in ordered]
    return Contacts(cells, pairs, xyz, normal, areas, (fit["walls"][cells] > 1e-7).all(axis=1),
                    ee, length, z, d, env_offsets - xyz @ normals_env.T, slope, dry_volume, cap)


def descendant_remap(source, dest, values):
    """Move pocket water to the same contact or to a contact between descendants."""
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


def distribute(capacity, weight, amount):
    """Apportion a water amount by weights while respecting remaining capacities."""
    available = np.maximum(0., capacity)
    assigned = np.zeros(len(weight))
    left = amount
    while left>1e-14:
        active = (available>0.)&(weight>0.)
        if not active.any():
            break
        want = left*weight[active]/weight[active].sum()
        take = np.minimum(want, available[active])
        assigned[active] += take
        available[active] -= take
        left = max(0., left-float(take.sum()))
    return assigned, left


class RetainingRemap:
    """Descendant remap that redeposits orphaned pocket water in nearby contacts."""

    def __init__(self, cap, active, age):
        self.cap, self.active, self.age = cap, active, age
        self.events = []
        self.retained = np.zeros(2)
        self.global_fallback_water = 0.
        self.max_residual = 0.

    def __call__(self, source, dest, amounts):
        placed, lost = descendant_remap(source, dest, amounts)
        if not self.active() or not np.any(lost):
            return placed, lost
        allowed_radius = np.min(np.divide(dest.outer_base-MARGIN, dest.outer_slope,
                                         out=np.full_like(dest.outer_base, np.inf),
                                         where=dest.outer_slope>1e-15), axis=1)
        capacity = np.maximum(0., allowed_radius)**3*self.cap.coeff/(
            VUNIT_FRACTION*dest.dry_volume)
        known = set(dest.pairs)
        orphaned = np.zeros(2)
        for k in np.flatnonzero(np.any(amounts!=0., axis=1)):
            a, b = source.pairs[k]
            if (a,b) in known or any((c.startswith(a) and d.startswith(b)) or (c.startswith(b) and d.startswith(a))
                                     for c,d in dest.pairs):
                continue
            water, salt = amounts[k]
            assert water>=0.
            share_cell = np.fromiter((c.startswith(a) or d.startswith(a) or c.startswith(b) or d.startswith(b)
                                      for c,d in dest.pairs), dtype=bool)
            distance_squared = np.sum((dest.xyz-source.xyz[k])**2, axis=1)
            weight = dest.areas/(distance_squared+.02**2)
            spare = np.maximum(0., capacity-placed[:,0])
            local_weight = np.where(share_cell, weight, 0.)
            deposit, left = distribute(spare, local_weight, water)
            fallback = left
            if left>1e-14:
                extra, left = distribute(spare-deposit, weight, left)
                deposit += extra
            if left>1e-12:
                raise ValueError(("Insufficient enclosed recipient volume", self.age(), a, b, water, left))
            if water>1e-14:
                ion_deposit = deposit*(salt/deposit.sum())
            else:
                allowed = spare>0.
                preference = np.where(allowed, local_weight, 0.)
                if preference.sum()==0.:
                    preference = np.where(allowed, weight, 0.)
                if preference.sum()==0.:
                    raise ValueError(("No enclosed salt recipient", a, b, salt))
                ion_deposit = salt*preference/preference.sum()
            placed += np.column_stack((deposit,ion_deposit))
            orphaned += (water, salt)
            self.global_fallback_water += fallback
            if water>=WET:
                self.events.append(dict(t=self.age(), pocket=(a,b), water=float(water), salt=float(salt),
                                        recipients=int(np.count_nonzero(deposit)),
                                        largest_receiver_fraction=float(deposit.max()/water),
                                        nonlocal_water=float(fallback)))
        np.testing.assert_allclose(orphaned,lost,rtol=1e-12,atol=1e-12)
        residual = np.max(abs(placed.sum(axis=0)-amounts.sum(axis=0)))
        self.max_residual = max(self.max_residual, float(residual))
        np.testing.assert_allclose(placed.sum(axis=0),amounts.sum(axis=0),rtol=1e-12,atol=1e-12)
        self.retained += orphaned
        return placed, np.zeros(2)


# --------------------------------------------------------------------------------------
# Persistent compartments (scaffolding)
# --------------------------------------------------------------------------------------

class Registry:
    """Stable cavity names and wet compartments that outlive their contact."""

    def __init__(self, cap):
        self.cap = cap
        self.identities = {}
        self.ghosts = {}
        self.former = {}
        self.serial = 0
        self.events = []
        self.max_error = 0.

    def identity(self, key):
        if key is None: return None
        key = tuple(key)
        if key not in self.identities:
            self.serial += 1
            self.identities[key] = (f"cavity-{self.serial:04d}",)*2
        return self.identities[key]

    def advect(self, transform):
        for value in self.ghosts.values():
            value["xyz"] = value["xyz"]@transform
            n = value["normal"]@np.linalg.inv(transform).T
            value["normal"] = n/np.linalg.norm(n)
            for link in value["links"]:
                link["mid"] = link["mid"]@transform
                link["length"] *= np.cbrt(abs(np.linalg.det(transform)))

    def add(self, source, i, values, t):
        original = source.pairs[i]
        key = self.identity(original)
        if key in self.ghosts:
            return key
        self.identities[key] = key
        self.former[original] = key
        links = []
        for e in np.flatnonzero((source.edge==i).any(axis=1)):
            a, b = source.edge[e]
            j = b if a==i else a
            links.append(dict(neighbor=source.pairs[j], mid=(source.xyz[a]+source.xyz[b])/2,
                              length=float(source.length[e])))
        self.ghosts[key] = dict(xyz=source.xyz[i].copy(), normal=source.normals[i].copy(),
                                cells=source.cells[i].copy(), area=float(source.areas[i]), links=links)
        self.identities.pop(original, None)
        self.events.append(dict(t=float(t), old_contact=original, compartment=key,
                                water=float(values[i,0]), salt=float(values[i,1]),
                                xyz=source.xyz[i].tolist(), neighbors=len(links), recipients=1))
        return key

    def augment(self, g, normals, offsets):
        keys = list(self.ghosts)
        if not keys: return
        n_original = len(g.pairs)
        ghost = [self.ghosts[key] for key in keys]
        g.pairs = list(g.pairs)+keys
        for name, extra in (
                ("xyz",[r["xyz"] for r in ghost]),("normals",[r["normal"] for r in ghost]),
                ("cells",[r["cells"] for r in ghost]),("areas",[r["area"] for r in ghost])):
            setattr(g, name, np.concatenate((getattr(g, name), np.asarray(extra))))
        env = offsets
        g.outer_base = np.vstack((g.outer_base, env-g.xyz[n_original:]@normals.T))
        cap = self.cap.height
        sphere = (1.+cap*cap)/(2.*cap)
        shift = sphere-cap
        cos = abs(g.normals[n_original:]@normals.T)
        slopes = np.where(cos>=shift/sphere, sphere-shift*cos, np.sqrt(np.maximum(0., 1.-cos*cos)))
        g.outer_slope = np.vstack((g.outer_slope, slopes))
        g.rim = np.r_[g.rim, np.zeros(len(keys), dtype=bool)]
        index = {key:i for i,key in enumerate(g.pairs)}
        edges, lengths, zvals, dvals = [], [], [], []
        seen = set(map(tuple, map(sorted, g.edge.tolist())))
        for key, value in self.ghosts.items():
            a = index[key]
            for old in value["links"]:
                neighbor = old["neighbor"]
                b = index.get(neighbor)
                if b is None:
                    b = index.get(self.former.get(neighbor))
                if b is None or a==b or tuple(sorted((a,b))) in seen: continue
                n, m = g.normals[a], g.normals[b]
                direction = np.cross(n, m)
                norm = np.linalg.norm(direction)
                if norm<1e-7: continue
                direction /= norm
                mid = np.linalg.solve(np.stack((n, m, direction)),
                    [n@g.xyz[a], m@g.xyz[b], direction@old["mid"]])
                length = old["length"]
                start = mid-.5*length*direction
                pair = tuple(sorted((a, b)))
                center = g.xyz[list(pair)]-start
                z = center@direction
                dist = np.linalg.norm(center-z[:,None]*direction, axis=1)
                edges.append(pair); lengths.append(length); zvals.append(z); dvals.append(dist)
                seen.add(pair)
        if edges:
            g.edge = np.vstack((g.edge, np.asarray(edges, dtype=int)))
            g.length = np.r_[g.length, lengths]
            g.z = np.vstack((g.z, zvals))
            g.d = np.vstack((g.d, dvals))


# --------------------------------------------------------------------------------------
# External resources (demand-driven cavitation scenario)
# --------------------------------------------------------------------------------------

RESOURCE_RADIUS = 40e-6
D_OUT = np.array([2.5e-9,.7e-9])
MORULA_O = 1.38e-15


def conductance_parameter(x):
    if x<.001:
        return x*x*(1/3-x*x/45)
    return x/np.tanh(x)-1


@lru_cache(maxsize=50000)
def root_for_flux(ratio):
    if ratio<=0: return 0.
    return brentq(lambda x:conductance_parameter(x)-ratio,0.,ratio+1.1,xtol=4e-14)


@dataclass(frozen=True)
class Scenario:
    oxygen_uM: float=50.
    glucose_mM: float=.2
    diffusivity_factor: float=1.
    outside_shell: bool=False
    uptake_radius: float=1.
    oxygen_end_fmol_s: float=3.44
    glucose_end_pmol_h: float=3.5

    def media(self):
        return np.array([self.oxygen_uM*1e-3,self.glucose_mM])

    def tissue_diffusion(self):
        return self.diffusivity_factor*np.array([1.e-9,.5e-9])

    def flux_endpoints(self):
        return (np.array([MORULA_O, .5e-12/3600 if self.glucose_end_pmol_h else 0.]),
                np.array([max(MORULA_O,self.oxygen_end_fmol_s*1e-15),self.glucose_end_pmol_h*1e-12/3600]))

    def resistance(self):
        tissue=(1/self.uptake_radius-1)/(4*np.pi*RESOURCE_RADIUS*self.tissue_diffusion())
        outside=1/(4*np.pi*RESOURCE_RADIUS*D_OUT) if self.outside_shell else np.zeros(2)
        return tissue,outside

    def profile(self,flux,points):
        """Exact first-order consumption in a sphere surrounded by inactive tissue."""
        medium=self.media()
        diff=self.tissue_diffusion()
        core=self.uptake_radius
        inside,outside=self.resistance()
        surface=medium-flux*outside
        edge=surface-flux*inside
        if np.any(edge<=0):
            return None
        root_=np.array([root_for_flux(float(v)) for v in flux/(4*np.pi*RESOURCE_RADIUS*core*diff*edge)])
        out=[]
        for r in points:
            if r>=core:
                local=surface-flux*(1/r-1)/(4*np.pi*RESOURCE_RADIUS*diff)
            else:
                u=r/core
                factor=np.ones_like(root_)
                nz=root_>0
                z=root_[nz]
                denominator=-np.expm1(-2*z)
                if u==0:
                    factor[nz]=2*z*np.exp(-z)/denominator
                else:
                    factor[nz]=np.exp(-z*(1-u))*(-np.expm1(-2*z*u))/(u*denominator)
                local=edge*factor
            out.append(local/medium)
        return np.array(out)


SCENARIO = Scenario(diffusivity_factor=.7, outside_shell=True,
                    uptake_radius=.5, oxygen_end_fmol_s=5.51, glucose_end_pmol_h=7.)
ANNULAR_MEAN = quad(lambda r: 3*r*r*np.exp(-.5*((r-.7)/.12)**2), 0., 1.)[0]


def supply_load(g, affine, n):
    relative_radius = np.clip(np.linalg.norm(g.xyz @ np.linalg.inv(affine), axis=1), 0., 1.)
    a, b = SCENARIO.flux_endpoints()
    physical_flux = a + np.clip((n-16) / 48, 0., 1.) * (b-a)
    c = SCENARIO.profile(physical_flux, relative_radius)
    if c is None:
        raise ValueError("Resource demand exceeds modeled supply")
    supply = np.prod(np.clip(c / np.array([.8, .85]), 0., 1.), axis=1)
    load = .78 + .3985*(np.exp(-.5*((relative_radius-.7)/.12)**2) - ANNULAR_MEAN)
    return supply, load


# --------------------------------------------------------------------------------------
# Cell development (cleavage, power-cell mechanics, gene network)
# --------------------------------------------------------------------------------------

def tie_direction(seed, address):
    """A fixed unit vector for a cell of an extra division round (the reference plan stops at 64 cells)."""
    import hashlib
    u = np.frombuffer(hashlib.sha256(f"tie|{seed}|{address}".encode()).digest()[:16], dtype=np.uint64)/2.**64
    z, phi = 2.*u[0]-1., 2.*np.pi*u[1]
    return np.array([np.sqrt(1.-z*z)*np.cos(phi), np.sqrt(1.-z*z)*np.sin(phi), z])


def division_schedule(seed, extra_rounds=0, span=8.):
    """The reference cleavage plan and its schedule {time: (wave, mothers)}.  Each extra round divides the cells of
    the round before in their order of birth ("0" daughters, then "1" daughters of each group) over `span` units,
    starting half a group interval after the last division, so every cell divides about one cycle after its birth."""
    p = ref.pregenerate_cleavage_plan(seed)
    t = 1.5
    schedule = {}
    for wave, (groups, time_span) in enumerate(zip(p["gen_batches"], (1.5, 1.5, 1.5, 1.5, 2., 8.))):
        for group in groups:
            schedule[t] = (wave, group)
            t += time_span / len(groups)
    if extra_rounds:
        p = dict(p, tie_vectors=dict(p["tie_vectors"]))
        groups, wave = list(p["gen_batches"][-1]), len(p["gen_batches"])-1
        for _ in range(int(extra_rounds)):
            wave += 1
            groups = [[a+bit for a in group] for group in groups for bit in "01"]
            last = max(schedule)
            for k, group in enumerate(groups):
                schedule[last+span/len(groups)*(k+1)] = (wave, group)
                for a in group:
                    p["tie_vectors"][a] = tie_direction(seed, a)
    return p, schedule


@contextmanager
def site_gradient(device):
    """Use the batched energy gradient on `device` inside the block; the reference one when `device` is ''."""
    if not device:
        yield
        return
    from embryo import power_cell_batch as pcb
    original = ref.adjoint_site_gradient

    def batched(sites, geom, env_normals, T_mat, W_vec, eps=1e-6):
        info = {}
        grad = pcb.gradient(sites, geom, env_normals, T_mat, W_vec, eps, device=device, info=info)
        if info["empty"] or not np.isfinite(grad).all():           # a cell lost with its kept planes: reference rebuild
            return original(sites, geom, env_normals, T_mat, W_vec, eps)
        return grad
    ref.adjoint_site_gradient = batched
    try:
        yield
    finally:
        ref.adjoint_site_gradient = original


def solve_geometry(sites, volumes, normals, offsets, guess=None):
    out = ref.constrain_compartments(sites, volumes, np.zeros(3), normals, offsets, guess, tol=1e-9)
    if out is None:
        out = ref.constrain_compartments(sites, volumes, np.zeros(3), normals, offsets, tol=1e-9)
    if out is None:
        raise ValueError("Constrained power-cell fit failed")
    return out


def split(plan, addresses, batch, sites, volumes, amounts, rates, polarity, fit, normals, offsets, cue):
    n = len(addresses)
    newborn_sites, newborn_volume, newborn_nutrient, newborn_polarity = [], [], [], []
    positions = sites.copy()
    volumes = volumes.copy()
    rates = rates.copy()
    transfer = np.zeros((n + len(batch), n))
    transfer[:n] = np.eye(n)
    for k, address in enumerate(batch):
        i = addresses.index(address)
        cell = ref.fast_power_cell(i, sites, fit["weights"], normals, offsets,
                                   interior_hint=fit["hints"][i], compute_moments=True)
        eig, vec = np.linalg.eigh(cell["cov"])
        tie = plan["tie_vectors"][address]
        if eig[-1] < 1.03**2 * max(eig[0], 1e-18) or eig[-1] - eig[-2] < .01*eig[-1]:
            direction = tie
        else:
            direction = vec[:, -1] * (1. if vec[:, -1] @ tie >= 0 else -1.)
        volume = ref.half_polyhedron_volume(i, sites, fit["weights"], normals, offsets,
                                           cell["vol_ctr"], direction)
        fraction = np.clip(volume / cell["vol"], .485, .515) if volume is not None else .5
        delta = .30 * np.cbrt(3 * cell["vol"] / (4*np.pi)) * direction
        positions[i] = cell["vol_ctr"] - delta
        newborn_sites.append(cell["vol_ctr"] + delta)
        newborn_volume.append((1 - fraction)*volumes[i])
        volumes[i] *= fraction
        transfer[i, i], transfer[n+k, i] = fraction, 1-fraction
        rates[i] *= .5
        newborn_nutrient.append(rates[i].copy())
        newborn_polarity.append(polarity[i])
    new_state = np.column_stack([transfer_amount(column, transfer) for column in amounts.T])
    if n == 1:
        bias = cue * amounts[0, 0]
        new_state[:, 0] += np.array([bias, -bias])
    np.testing.assert_allclose(new_state.sum(axis=0), amounts.sum(axis=0), rtol=1e-12, atol=1e-12)
    new_addresses = [a + "0" if a in batch else a for a in addresses] + [a + "1" for a in batch]
    return (new_addresses, np.vstack((positions, newborn_sites)), np.r_[volumes, newborn_volume],
            new_state, np.vstack((rates, newborn_nutrient)), np.r_[polarity, newborn_polarity])


def signal_network(sites, fit, volumes, contact, water_unit, fluid):
    d = cdist(sites, sites)
    g = np.divide(ref.G_SCALE * fit["areas"] * R0, d, out=np.zeros_like(d), where=d>0)
    np.fill_diagonal(g, 0.)
    cap = CFG["eta"]*volumes
    if contact is not None:
        extra = np.bincount(contact.cells.ravel(), np.repeat(.5*water_unit*fluid, 2), minlength=len(volumes))
        cap = cap + extra
    return g, cap


def kinetics(volumes, rates, g, cap, decay=None, tau_g=None, gene_rate_scale=1.):
    return AmountRegulatoryNetwork(volumes, cap, g, np.arange(len(volumes)), rates[:, 0], rates[:, 1],
                                   CFG["theta"] if decay is None else decay, CFG["length_squared"],
                                   alpha=CFG["alpha"], K=CFG["K"],
                                   tau_g=CFG["tau_g"] if tau_g is None else tau_g, tau_f=CFG["tau_f"],
                                   gene_rate_scale=gene_rate_scale)


def move_cells(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume, pressure):
    """Pocket traction, envelope strain and one guarded power-cell relaxation step."""
    n = len(sites)
    moment = np.zeros((3, 3))
    force = np.zeros_like(sites)
    if contact is not None and fluid[:, 0].sum() > 0.:
        w = fluid[:, 0]
        p = pressure(w, rho[contact.cells].mean(axis=1))
        traction = w * p
        moment = np.einsum("i,ij,ik->jk", traction, contact.normals, contact.normals)
        moment -= EYE*np.trace(moment)/3
        moment /= max(float(traction.sum()), .8)
        cell_push = traction[:, None]*contact.normals
        np.add.at(force, contact.cells[:, 0], -cell_push)
        np.add.at(force, contact.cells[:, 1], cell_push)
    strain += -expm1(-dt/DONOR_RELAX) * (.09*moment-strain)
    total_water = float(fluid[:, 0].sum()) if contact is not None else 0.
    normals, offsets, affine = envelope(strain, total_water)
    new_sites = sites @ np.linalg.solve(current_affine, affine)
    speed = force / max(.8, float(np.sum(np.linalg.norm(force, axis=1))))
    new_sites += dt * .06 * R0 * speed
    guess = fit["weights"] * (np.linalg.det(affine)/np.linalg.det(current_affine))**(2/3)
    gm = solve_geometry(new_sites, volume, normals, offsets, guess)
    tensions = ref.GAMMA_CC0*(1. + .25*(rho[:, None]+rho[None, :])/2)
    np.fill_diagonal(tensions, 0.)
    wall = ref.WALL_CELL*(1. + .15*pol)
    new_sites, gm, _ = ref.relax_step_guarded(new_sites, gm, volume, np.zeros(3), normals, offsets,
                                             tensions, wall, has_lumen=False, step_dt=.10*dt)
    err = abs(gm["v_env"] - dry_volume*(1 + VUNIT_FRACTION*total_water))/dry_volume
    if err > 1e-9:
        raise ValueError(("Envelope and water volume inconsistency", err))
    return new_sites, gm, (normals, offsets), affine


def marker_readout(net, amounts, fit, addresses):
    y = net.concentrations(amounts.T.ravel())
    n = len(addresses)
    labels = net.kinetics.classify(y)
    gentle = net.kinetics.classify(y, (.15, .85))
    inner = fit["walls"] <= 1e-7
    c = y[2*n:]
    root_ = np.array([a[:1] for a in addresses])
    delta = float(c[root_=="0"].mean()-c[root_=="1"].mean()) if np.any(root_=="0") and np.any(root_=="1") else None
    founders = {a: [int(np.sum((root_ == a) & inner & (labels == sign))) for sign in (1,-1,0)] for a in ("0","1")}
    inner_freq = [int(np.sum(inner & (labels == sign))) for sign in (1,-1,0)]
    return dict(f_sd=float(np.std(c)), f_log_sd=float(np.std(np.log(np.maximum(c, 1e-100)))), f_bias=delta,
                counts=[int(np.sum(labels == sign)) for sign in (1,-1,0)], inner_counts=inner_freq,
                inner_counts_wide=[int(np.sum(inner & (gentle == sign))) for sign in (1,-1,0)], founders=founders,
                state=y.reshape(3, n).T.tolist(), labels=labels.tolist(), inner=inner.tolist(), addresses=list(addresses))


def groups(g, connected):
    n = len(g.pairs)
    a, b = g.edge[connected].T
    matrix = coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    return connected_components(matrix.tocsr(), directed=False)[1]


# --------------------------------------------------------------------------------------
# Finite slit between two pockets sharing a contact edge
# --------------------------------------------------------------------------------------

def start_and_direction(g, edge):
    i, j = g.i[edge], g.j[edge]
    x, y = g.x[[i, j]]
    n, m = g.normal[[i, j]]
    direction = np.cross(n, m)
    direction /= np.linalg.norm(direction)
    if direction @ (y - x) * (g.q[edge] - g.p[edge]) < 0:
        direction *= -1
    start = np.linalg.solve(np.stack((n, m, direction)), np.array([n @ x, m @ y, direction @ x - g.p[edge]]))
    for center, proj, dist in zip((x, y), (g.p[edge], g.q[edge]), (g.d[edge], g.e[edge])):
        offset = center - start
        np.testing.assert_allclose(offset @ direction, proj, atol=1e-10)
        np.testing.assert_allclose(np.linalg.norm(offset - proj * direction), dist, atol=1e-10)
    return start, direction


@dataclass
class Section:
    width: float = 0.
    area: float = 0.
    conductance: float = 0.
    max_gap: float = 0.
    bounds: tuple = (0., 0.)


class InfeasibleNeck(ValueError):
    """A prescribed opening would require more liquid than its donor holds."""


class Slit:
    def __init__(self, shape, geom, edge, intervals):
        self.ref = shape
        self.geom = geom
        self.edge = edge
        self.pair = np.array([geom.i[edge], geom.j[edge]])
        self.length = float(geom.length[edge])
        self.z = np.linspace(0., self.length, intervals + 1)
        self.dz = self.z[1] - self.z[0]
        center = (geom.p[edge] + geom.q[edge]) / 2
        relative = (self.z - center) / .06
        self.mode = np.maximum(0, 1 - relative**2)**2
        self.radial_sq = np.array([(self.z - geom.p[edge])**2 + geom.d[edge]**2,
                                   (self.z - geom.q[edge])**2 + geom.e[edge]**2])
        self.start, self.direction = start_and_direction(geom, edge)
        self.volume_unit = geom.hull_volume * shape.WATER_FRACTION

    def lines(self, v, lift):
        r = self.geom.radii(v)
        cap = self.ref.CAP_HEIGHT
        sphere = r * (1 + cap**2) / (2 * cap)
        shift = sphere - cap * r
        inside = 2 * (np.sqrt(np.maximum(0., sphere[:, None]**2 - self.radial_sq)) - shift[:, None])
        radial = np.sqrt(self.radial_sq)
        deficit = 2 * np.tan(self.ref.THETA) * (r[:, None] - radial)
        gap = np.where(radial <= r[:, None], inside, deficit)
        return gap + lift * self.mode

    def section(self, gaps):
        a, b = gaps[:, :-1], gaps[:, 1:]
        if np.all(gaps[0] <= 0) or np.all(gaps[1] <= 0):
            return Section()
        slope = b - a
        hit = -a / np.where(slope != 0, slope, 1.)
        lo = np.max(np.where(a < 0, np.clip(hit, 0., 1.), 0.), axis=0)
        hi = np.min(np.where(b < 0, np.clip(hit, 0., 1.), 1.), axis=0)
        active = (hi > lo) & (np.maximum(a, b) > 0).all(axis=0)
        if not active.any():
            return Section()
        lo, hi = lo[active], hi[active]
        at = (hi + lo)[:, None] / 2 + (hi - lo)[:, None] / 2 * GAUSS
        h = np.maximum(a[:, active, None] + slope[:, active, None] * at, 0.)
        weight = (hi - lo)[:, None] * self.dz * WEIGHTS
        h1, h2 = h**3
        inverse = np.maximum(h1 + h2, 1e-99)
        indices = np.flatnonzero(active)
        return Section(width=float(weight.sum()), area=float(np.sum(np.minimum(h[0], h[1]) * weight)),
                       conductance=float(G_SCALE * np.sum(h1 * h2 / inverse * weight)),
                       max_gap=float(np.minimum(h[0], h[1]).max()),
                       bounds=(float(self.z[indices[0]] + self.dz * lo[0]),
                               float(self.z[indices[-1]] + self.dz * hi[-1])))

    def reconstruct(self, owned, lift):
        if min(owned) <= 1e-14:
            return owned.copy(), 0.

        def capacity(v):
            return LENGTH / self.volume_unit * self.section(self.lines(v, lift)).area

        if capacity(owned) == 0.:
            return owned.copy(), 0.
        smallest = min(owned)
        difference = owned - smallest
        available = 2 * smallest
        required = capacity(difference)
        if required >= available:
            raise InfeasibleNeck({"available": float(available), "needed_at_limit": float(required),
                                  "lift": float(lift), "pair_owned": owned.tolist()})

        def balance(radius):
            free = radius**3
            return 2 * (smallest - free) - capacity(difference + free)

        radius = brentq(balance, 0., np.cbrt(smallest), xtol=5e-15)
        free = radius**3
        led = difference + free
        storage = 2 * (smallest - free)
        if abs(storage - capacity(led)) > 1e-11:
            raise ValueError(("Geometric storage reconstruction did not close", storage, capacity(led),
                              available, required, lift, owned.tolist()))
        return led, storage


# --------------------------------------------------------------------------------------
# Hydraulic laws
# --------------------------------------------------------------------------------------

def reduce_routes(adjacency, terminals):
    """Return wet-to-wet conductance after eliminating interior dry junctions."""
    if len(terminals)<2:
        return np.empty((0,2),dtype=int),np.empty(0)
    _,component=connected_components(adjacency,directed=False)
    lap=diags(np.asarray(adjacency.sum(axis=1)).ravel(),format="csr")-adjacency
    eff_edges,coeff=[],[]
    wet=np.zeros(adjacency.shape[0],dtype=bool)
    wet[terminals]=True
    for label in np.unique(component[terminals]):
        ids=np.flatnonzero(wet & (component==label))
        if len(ids)<2:
            continue
        dry=np.flatnonzero(~wet & (component==label))
        reduced=lap[ids][:,ids].toarray()
        if len(dry):
            block=lap[dry][:,ids].toarray()
            dry_system=splu(lap[dry][:,dry].tocsc())
            reduced-=block.T@dry_system.solve(block)
        i,j=np.triu_indices(len(ids),k=1)
        values=-reduced[i,j]
        assert values.min(initial=0.)>=-1e-12
        np.testing.assert_allclose(reduced.sum(axis=1),0.,atol=2e-12,rtol=0.)
        active=values>0.
        eff_edges.extend(np.column_stack((ids[i[active]],ids[j[active]])))
        coeff.extend(values[active])
    return np.asarray(eff_edges,dtype=int).reshape(-1,2),np.asarray(coeff)


def liquid_network(n, edges, conductance, wet, terminal_pressure):
    """Return dry-node pressures and nearby wet sources in the axial network."""
    a,b = edges.T
    one = coo_matrix((conductance,(a,b)),shape=(n,n)).tocsr()
    adj = one+one.T
    pressure = terminal_pressure.copy()
    source = np.full(n,-1,dtype=int)
    source[wet] = np.flatnonzero(wet)
    if not (len(edges) and wet.any()):
        return pressure,source,adj
    _,label = connected_components(adj,directed=False)
    linked = np.unique(edges)
    actual = linked[wet[linked]]
    if not len(actual):
        return pressure,source,adj
    interior = linked[~wet[linked]&np.isin(label[linked],label[actual])]
    if len(interior):
        lap = diags(np.asarray(adj.sum(axis=1)).ravel(),format="csr")-adj
        pressure[interior] = spsolve(lap[interior][:,interior].tocsc(),adj[interior]@pressure)
    resist = adj.copy()
    resist.data = 1./resist.data
    _,_,near = dijkstra(resist,directed=False,indices=actual,min_only=True,return_predecessors=True)
    on = near>=0
    source[on] = near[on]
    return pressure,source,adj


def film_geometry(g, normals, offsets, gap):
    """Length and minimum envelope margin of a narrow two-segment contact strip."""
    a,b = g.edge.T
    p,q = g.xyz[a],g.xyz[b]
    n,m = g.normals[a],g.normals[b]
    direction = np.cross(n,m)
    direction /= np.linalg.norm(direction,axis=1)[:,None]
    reverse = (np.einsum("ij,ij->i",direction,q-p)*(g.z[:,1]-g.z[:,0]))<0.
    direction[reverse] *= -1.
    matrix = np.stack((n,m,direction),axis=1)
    rhs = np.column_stack((np.einsum("ij,ij->i",n,p),np.einsum("ij,ij->i",m,q),
                           np.einsum("ij,ij->i",direction,p)-g.z[:,0]))
    origin = np.linalg.solve(matrix,rhs[...,None])[...,0]
    bend = ((g.d[:,1]*g.z[:,0]+g.d[:,0]*g.z[:,1])
            /np.maximum(g.d.sum(axis=1),1e-30))
    seam = origin+np.clip(bend,0.,g.length)[:,None]*direction
    length = np.linalg.norm(p-seam,axis=1)+np.linalg.norm(q-seam,axis=1)
    breadth = np.minimum(g.length,.04)
    margin = (offsets-np.maximum(np.maximum(p@normals.T,q@normals.T),seam@normals.T)).min(axis=1)
    margin -= .5*np.hypot(breadth,gap)
    return length,breadth,margin


def ownership(edges, amounts, n):
    return .5*np.bincount(edges.ravel(),np.repeat(amounts,2),minlength=n)


def owners(edges, bank, n):
    return np.column_stack([ownership(edges, bank[:,i], n) for i in (0,1)])


def charge(edges, capacity, bank, suppliers, free, bulk, floor):
    """Move a bounded amount from each donor into its prescribed film bank."""
    requested = np.maximum(0., capacity-bank[:,0])*(suppliers>=0)
    donor = np.maximum(0, suppliers)
    want = np.bincount(donor, requested, minlength=len(free))
    fraction = np.divide(np.maximum(0., free), want, out=np.ones_like(free), where=want>0.)
    water = requested*np.minimum(1., fraction[donor])
    concentration = (bulk[:,1]+floor)/(bulk[:,0]+floor)
    amount = np.column_stack((water, water*concentration[donor]))
    withdrew = np.column_stack([np.bincount(donor, amount[:,i], minlength=len(free)) for i in (0,1)])
    return amount, owners(edges, amount, len(free))-withdrew


def advance_gap(h, pressure, load, stiffness, length, dt, viscosity, clock):
    """Advance constant-net-load squeeze mobility, bounded by wall equilibrium."""
    drive = pressure-load-stiffness*h
    equilibrium = np.divide(pressure-load, stiffness, out=np.full_like(h,np.inf), where=stiffness>0.)
    equilibrium = np.maximum(0.,equilibrium)
    ratio = 1.-2.*dt*clock*drive*h**2/(3.*viscosity*length**2)
    raw = np.divide(h,np.sqrt(np.maximum(ratio,1e-60)))
    return np.where(drive>=0.,np.minimum(raw,equilibrium),np.maximum(raw,equilibrium))


def feed_pockets(film_delta, pre_exchange, floor, fraction):
    """Replace a fraction of the actual net film export, at source concentration."""
    exported = np.maximum(0.,-film_delta[:,0])
    water = fraction*exported
    concentration = (pre_exchange[:,1]+floor)/(pre_exchange[:,0]+floor)
    return np.column_stack((water, water*concentration))


# --------------------------------------------------------------------------------------
# Contact network: elastic necks, slit storage and charged films
# --------------------------------------------------------------------------------------

class ContactNetwork:
    """Per-step pocket network: neck lifts, slit storage reconstruction and film banks."""

    def __init__(self, model, g, normals, offsets):
        p = model.p
        self.model, self.g, self.cap = model, g, model.cap
        self.normals,self.offsets = normals, offsets/R0
        intervals = model.intervals
        self.intervals = intervals
        self.a,self.b = g.edge.T
        self.keys = [tuple(sorted((g.pairs[a],g.pairs[b]))) for a,b in g.edge]
        modes, blocked = model.modes, model.blocked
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
        self.shape = SimpleNamespace(CAP_HEIGHT=self.cap.height,THETA=self.cap.theta,WATER_FRACTION=.01)
        self.previous = None
        self.failures = []
        self.dry_step = 0.
        self.net_step = np.zeros(len(self.g.pairs))
        self.bank = None
        self.active_edges = np.empty(0,dtype=int)
        if not (model.angle_switched and p.adaptive_film_routes):
            return
        # Charged films along safe contact-edge strips (unsupported-film-drainage).
        scale = p.length_um_per_unit(self.g.dry_volume)
        length,width,margin = film_geometry(self.g,self.normals,self.offsets,0.)
        self.length,self.width = scale*length,scale*width
        self.safe = (margin>=MARGIN)&(length>0.)&(width>0.)
        open_width = (2.*(margin-MARGIN)+width)*scale
        self.max_gap = np.sqrt(np.maximum(0.,open_width**2-self.width**2))*self.safe
        self.safe &= self.max_gap>=model.entry
        self.cross_area = self.width*self.length/model.water
        self.capacity = self.cross_area*self.max_gap
        self.inverse_mobility = np.divide(12.*p.viscosity_pa_s*self.length*model.water,
                                         self.width*model.clock,out=np.full(len(length),np.inf),where=self.safe)
        self.stiffness = np.divide(6.*model.tension,self.width**2,out=np.zeros(len(width)),where=self.safe)
        area = self.g.areas
        face = area[self.g.edge].mean(axis=1)
        n_cells = len(np.unique(self.g.cells))
        cell_radius = p.dry_radius_um/np.cbrt(n_cells)
        factor = np.clip(np.sqrt(np.median(area)/np.maximum(face,1e-30)),.5,2.)
        self.load = (p.film_load_factor*2.*model.tension/cell_radius*factor)
        self.key_index = {key:i for i,key in enumerate(self.keys) if self.safe[i]}
        self.pocket_index = {key:i for i,key in enumerate(self.g.pairs)}
        self.bank = np.array([model.bank.get(key,(0.,0.)) for key in self.keys])
        self.configure()
        model.released += max(0.,sum(v[0] for v in model.bank.values())-
                              float(self.bank[:,0].sum()))

    # -- film banks -------------------------------------------------------------------
    def configure(self):
        supplier = {}
        self.connected_routes = 0
        for donor, chain in self.model.plan:
            if all(key in self.key_index for key in chain):
                self.connected_routes += 1
                for key in chain:
                    supplier.setdefault(self.key_index[key], self.pocket_index.get(donor,-1))
        self.active_edges = np.array(sorted(supplier),dtype=int)
        self.suppliers = np.array([supplier[i] for i in self.active_edges],dtype=int)
        active_capacity = np.zeros(len(self.bank))
        active_capacity[self.active_edges] = self.capacity[self.active_edges]
        factor = np.divide(active_capacity, self.bank[:,0], out=np.ones(len(self.bank)),
                           where=self.bank[:,0]>0.)
        self.bank *= np.minimum(1.,factor)[:,None]
        self.refresh_storage()

    def refresh_storage(self):
        self.held = owners(self.g.edge, self.bank, len(self.g.pairs))
        self.inventory = float(self.bank[:,0].sum())

    def state(self, free, clear, rho):
        m = self.model
        ix = self.active_edges
        h = self.bank[ix,0]/self.cross_area[ix]
        flowing = h>=m.entry*(1.-1e-10)
        chosen = ix[flowing]
        wet = (free>=WET)&(clear>=MARGIN)
        previous_pressure = np.zeros(len(free))
        if m.p.pressure_law == "local":
            previous_pressure[wet] = m.laplace*free[wet]**(-1/3)
        else:
            previous_pressure[wet] = m.continuous_pressure(free, rho, self.g)[wet]
        p,source,adj = liquid_network(len(free),self.g.edge[chosen],
                                      h[flowing]**3/self.inverse_mobility[chosen],wet,previous_pressure)
        edges,mobility = reduce_routes(adj,np.flatnonzero(wet))
        direct = np.asarray(adj[edges[:,0],edges[:,1]]).ravel() if len(edges) else np.empty(0)
        dry = np.clip(1.-direct/mobility,0.,1.)
        return edges,mobility,dry,h,p,source

    def change(self, h, p, source, free, bulk, delta, floor, dt):
        m = self.model
        ix = self.active_edges
        if not len(ix):
            return
        entry = m.entry
        ends = self.g.edge[ix]
        accessible = source[ends]>=0
        pressures = np.where(accessible,p[ends],-np.inf)
        proper_source = source[ends[np.arange(len(ix)),np.argmax(pressures,axis=1)]]
        linked = accessible.any(axis=1)
        load, stiffness = self.load[ix],self.stiffness[ix]
        mean = np.where(accessible,p[ends],0.).sum(axis=1)/np.maximum(1,accessible.sum(axis=1))
        seed_pressure = np.maximum(pressures.max(axis=1),0.)
        opening = (h<entry*(1.-1e-10))&linked
        candidate = advance_gap(h,mean,load,stiffness,self.length[ix],dt,m.p.viscosity_pa_s,m.clock)
        seed = seed_pressure>=load+stiffness*entry
        trial = np.where(opening,np.where(seed,entry,0.),candidate)
        trial = np.where((trial<entry*(1.-1e-10))&(trial<h)&linked,0.,trial)
        trial = np.where(linked,np.minimum(trial,self.max_gap[ix]),h)
        target = trial*self.cross_area[ix]
        old = self.bank[ix].copy()
        retained = np.divide(target,old[:,0],out=np.ones(len(ix)),where=old[:,0]>0.)
        self.bank[ix] *= np.minimum(1.,retained)[:,None]
        m.released += float(np.sum(old[:,0]-self.bank[ix,0]))
        amount, debit = charge(ends,target,self.bank[ix],proper_source,
                               free+delta[:,0],bulk+delta,floor)
        self.bank[ix] += amount
        m.charged += float(amount[:,0].sum())
        delta += debit
        self.refresh_storage()

    # -- slit storage reconstruction --------------------------------------------------
    def slit(self, e):
        if e not in self.instances:
            self.instances[e] = Slit(self.shape,self.adapted,e,self.intervals)
        return self.instances[e]

    def section(self, e, free):
        throat = self.slit(e)
        return throat.section(throat.lines(free,self.lift[e]))

    def near(self, owned, potential):
        r = self.g.radius(owned)[self.g.edge] + self.lift[:,None]/(2*np.tan(self.cap.theta))
        h = np.sqrt(np.maximum(0.,r*r-self.g.d*self.g.d))
        lo = np.maximum(0.,np.max(self.g.z-h,axis=1))
        hi = np.minimum(self.g.length,np.min(self.g.z+h,axis=1))
        return np.flatnonzero(potential & (hi>lo) & (r>self.g.d).all(axis=1))

    def cavity_volume(self, e, free_pair):
        return LENGTH/self.slit(e).volume_unit*self.section(e,free_pair).area

    def unconstrained_group(self, owned, free, edges):
        if len(edges)==1:
            e = int(edges[0])
            pair = self.g.edge[e]
            try:
                v,s = self.slit(e).reconstruct(owned[pair],self.lift[e])
            except InfeasibleNeck:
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

    def solve_group(self, owned, free, edges):
        """Water-constrained slit law: scale an infeasible lift back to a feasible one."""
        m = self.model
        result,bad = self.unconstrained_group(owned,free,edges)
        if bad is None:
            m.unconstrained_solves += 1
            return result,None
        m.save_fixture("graph", self, owned, free, edges, graph=True)
        asked = self.lift[edges].copy()
        zero = asked*0.
        self.lift[edges] = zero
        at_zero,zero_bad = self.unconstrained_group(owned,free,edges)
        if zero_bad is not None:
            raise ValueError(("No feasible slit at zero lift",self.age,edges.tolist()))
        m.save_fixture("slit", self, owned, free, edges, asked=asked)
        lo,hi = 0.,1.
        for _ in range(PROJECTION_ITERATIONS):
            factor = (lo+hi)/2.
            self.lift[edges] = asked*factor
            trial,failed = self.unconstrained_group(owned,free,edges)
            if failed is None:
                lo = factor
            else:
                hi = factor
        factor = lo*(1.-1e-4)
        self.lift[edges] = asked*factor
        accepted,bad = self.unconstrained_group(owned,free,edges)
        if bad is not None:
            raise ValueError(("Feasibility bracket failed",self.age,lo,hi))
        nodes,volume = accepted["free"]
        share = .5*np.bincount(self.g.edge[accepted["edge"]].ravel(),
                              np.repeat(accepted["store"],2),minlength=len(owned))
        err = float(abs(volume+share[nodes]-owned[nodes]).max(initial=0.))
        if err>1e-10:
            raise ValueError(("Constrained reconstruction budget",err))
        m.projections += 1
        m.project_error = max(m.project_error,err)
        m.min_factor = min(m.min_factor,factor)
        if len(m.events)<200:
            m.events.append(dict(t=self.age,edges=[self.keys[e] for e in edges],
                                 requested_lift=asked.tolist(),accepted_lift=self.lift[edges].tolist(),
                                 lower=lo,upper=hi,factor=factor,storage=float(sum(accepted["store"])),
                                 smallest_free=float(min(volume)),error=err))
        return accepted,None

    def recover(self, owned, t):
        """Free bulk water per pocket after film banks and slit storage."""
        full_owned = owned
        if self.bank is not None:
            bulk = owned-self.held[:,0]
            if bulk.min(initial=0.) < -1e-11:
                raise ValueError(("Film water exceeded owner inventory",t,float(bulk.min())))
            owned = np.maximum(0.,bulk)
        self.age = t
        result = self.reconstruct(owned, t)
        self.last_free, _, self.last_clear, *_ = result
        self.last_owned = full_owned
        return result

    def reconstruct(self, owned, t):
        n = len(owned)
        while True:
            guess = np.minimum(owned,self.previous) if self.previous is not None else owned
            wet = (owned[self.g.edge]>=WET).all(axis=1)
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
                if abs(store[e]-LENGTH*x.area/self.slit(int(e)).volume_unit)>2e-10:
                    raise ValueError("Geometric slit volume does not match multi-edge storage")
                width[e],area[e],mobility[e] = x.width,x.area,x.conductance
                loc = self.slit(int(e))
                points = loc.start+np.array(x.bounds)[:,None]*loc.direction
                rim_clearance[e] = min(rim_clearance[e]-self.lift[e]/2.,
                                       float(np.min(self.offsets-points@self.normals.T)
                                             -(LENGTH+x.max_gap+self.lift[e])/2))
                if rim_clearance[e]<=0.:
                    bad = int(e)
                    break
            if bad is not None:
                self.remove(bad,t,"neck_boundary_clearance")
                continue
            self.previous = free
            return free,store,clearance,width,area,mobility,rim_clearance,error

    def remove(self, e, t, cause):
        self.blocked[e] = True
        self.lift[e] = 0.
        self.engaged[e] = False
        self.failures.append(dict(edge=self.keys[e],time=float(t),cause=cause))

    def advance(self, free, pressure, area, dt):
        """Relax neck lifts towards the pocket-pressure load."""
        pair_vol = free[self.g.edge]
        wet = (pair_vol>=WET).all(axis=1)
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
        if self.bank is not None:
            self.model.bank = {self.keys[i]:tuple(self.bank[i]) for i in np.flatnonzero(self.bank[:,0])}
        return ({key:float(self.lift[i]) for i,key in enumerate(self.keys) if self.engaged[i]},
                {key for i,key in enumerate(self.keys) if self.blocked[i]})


# --------------------------------------------------------------------------------------
# Live model
# --------------------------------------------------------------------------------------

class LiveCavity:
    """Zygote-to-64-cell development with live contact-pocket hydraulics."""

    def __init__(self, params: LiveCavityParams | None = None):
        p = self.p = params or LiveCavityParams.archived()
        if p.pressure_law not in ("local", "continuous"):
            raise ValueError(f"Unknown pressure law {p.pressure_law!r}")
        if p.hydraulic_model not in ("archived", "lens"):
            raise ValueError(f"Unknown hydraulic model {p.hydraulic_model!r}")
        if p.hydraulic_model == "lens" and (p.persistent_compartments or p.external_donor_supply
                                            or p.adaptive_film_routes):
            raise ValueError("The lens model does not use the archived test scaffolding")
        self.is_lens = p.hydraulic_model == "lens"
        if p.body_fraction is not None and not self.is_lens:
            raise ValueError("Pocket bodies need the lens model")
        self.lens_events = []
        self.grn_options = {}
        self.lens_trace = []
        self.lens_dropped = 0.
        # Independent lens water ledger (model water units); see account().
        self.lens_ledger = dict(influx=0., efflux=0., seed_filled=0., closed_removed=0., volume_change=0.,
                                residual=0., residual_abs=0., residual_step_max=0., exchange_residual=0.)
        self.lens_status = set()
        self.seed_cache = {}
        self.lens_age = 0.
        self.cap = CapShape()
        self.cap.set_angle(p.early_angle_deg)
        self.water = p.water_um3
        self.water_pl = p.water_pl
        self.clock = p.time_unit_s
        self.laplace = p.laplace_pa
        self.tension = p.tension_pa_um
        self.entry = float(p.film_entry_um)
        self.small = p.dt*p.hydraulic_fraction
        self.intervals = int(p.slit_intervals) if p.slit_intervals is not None else (256 if p.dt==.5 else 512)
        self.angle_switched = False
        self.modes = {}
        self.blocked = set()
        self.cached_free = None
        self.net = None
        self.contact_rho = None
        # Film routes and banks.
        self.bank = {}
        self.plan = []
        self.last_rank = -1.
        self.choices = []
        self.charged = 0.
        self.released = 0.
        self.film_water = 0.
        self.lowest_film_limiter = 1.
        self.balance = np.zeros(2)
        # External donor supply.
        self.native_budget = np.zeros(2)
        self.injected = np.zeros(2)
        self.released_at_remap = np.zeros(2)
        self.liquid_end = np.zeros(2)
        self.donor_water = {}
        self.native_support = 0.
        self.first_feed = None
        self.max_donors = 0
        self.highest_rate = 0.
        # Water-constrained slit projection.
        self.projections = 0
        self.unconstrained_solves = 0
        self.events = []
        self.fixtures = []
        self.project_error = 0.
        self.min_factor = 1.
        # Persistent compartments and remap.
        self.registry = Registry(self.cap)
        self.bounds = None
        self.persistent_residual = 0.
        self.allocator = RetainingRemap(self.cap, lambda: self.angle_switched,
                                        lambda: self.net.age if self.net is not None else self.lens_age)
        # Records.
        self.observer = None      # optional read-only callback(t, graph, supply, load, rho, seal)
        self.failures = []
        self.storage_balance = 0.
        self.directed_inflow = {}
        self.individual_tail = []
        self.trace = []

    # -- pressure laws ----------------------------------------------------------------
    def continuous_pressure(self, free, rho, g):
        """``(1 + 0.22 rho) Lambda v / (v + v0)^(4/3)`` in Pa (continuous-hydraulic-wetness)."""
        p = self.p
        scale = p.length_um_per_unit(g.dry_volume)
        v0 = g.areas*scale**2*self.entry/self.water
        v = np.maximum(free, 0.)
        tension = 1. if rho is None else 1.+p.identity_tension*rho
        return tension*self.laplace*v/(v+v0)**(4./3.)

    def driver(self, g, owned, free, rho):
        """Native pocket pressure in units of ``pressure_unit_pa``."""
        p = self.p
        if self.is_lens:
            return self.lens_pressure(owned, rho)/p.pressure_unit_pa
        if p.pressure_law == "continuous":
            return self.continuous_pressure(free, rho, g)/p.pressure_unit_pa
        film = FILM
        gamma = p.gamma_reference*(.025+film)**(4/3)
        local = (p.pressure_offset+p.compliance*free
                 +gamma*(1.+p.identity_tension*rho)*((free+film)**(-1/3)-film**(-1/3)))
        return np.maximum(0.,local+p.envelope_stiffness*max(owned.sum()-p.envelope_slack,0.))

    # -- graph ------------------------------------------------------------------------
    def graph(self, g, normals, offsets):
        self.bounds = (normals.copy(),offsets.copy())
        self.net = ContactNetwork(self, g, normals, offsets)
        return self.net

    def activate(self, g, normals):
        self.cap.set_angle(self.p.cap_angle_deg)
        g.outer_slope = cap_slope(abs(g.normals@normals.T), self.cap.height)
        self.angle_switched = True

    # -- membrane, slit and film exchange --------------------------------------------
    def native_rates(self, g, fluid, free, pressure, mobility, clearance, row, stress, seal, dt):
        """Membrane water/salt exchange, slit flow between pockets and donor limiter."""
        p = self.p
        owned,salt = fluid.T
        c = (salt+FILM)/(owned+FILM)
        eligible = (row["load"]>1.-.85*stress)|(free>=WET)
        face = g.areas*eligible
        seal_factor = float(ref.smoothstep01((seal-ref.S_SEAL)/ref.DELTA_S_SEAL))
        head = p.membrane_permeability*face/max(face.sum(),1e-15)*(p.osmotic_ratio*(c-1.)-pressure)
        inlet = np.maximum(head,0.)
        outlet = -np.minimum(head,0.)*free/(free+FILM)
        leak = (2.*np.clip(-clearance/.02,0.,1.)+2.*g.rim*(1.-seal_factor))*free
        ions = p.pump_rate*np.minimum(face/np.median(g.areas),1.)*(1.-c+p.pump_gain*seal_factor*row["supply"])
        a,b = g.edge.T
        dP = pressure[a]-pressure[b]
        up = np.where(dP>=0,a,b)
        down = np.where(dP>=0,b,a)
        f = abs(dP)*eligible[down]*free[up]/(free[up]+FILM)
        eq = (mobility+.08*ref.SLIT_CONDUCTANCE_SCALE*g.length/.1)*f
        discharge = np.bincount(up,eq,minlength=len(free))+outlet+leak
        bound = np.minimum(1.,free/np.maximum(dt*discharge,1e-30))
        eq *= bound[up]
        bath = inlet-(outlet+leak)*bound
        ions -= c*leak*bound
        slit_flow = np.copysign(mobility*f*bound[up],dP)

        def difference(x,ext):
            return ext+np.bincount(down,x,minlength=len(free))-np.bincount(up,x,minlength=len(free))

        water_delta = dt*difference(eq,bath)
        salt_delta = dt*difference(c[up]*eq,ions)
        return np.column_stack((water_delta,salt_delta)),dt*np.array([bath.sum(),ions.sum()]),slit_flow,float(
            bound[discharge>0.].min(initial=1.))

    def film_exchange(self, edges, conductance, free, fluid, native_delta, film_floor, dt):
        """Conservative exchange substep through reduced film routes, one donor budget."""
        a, b = edges.T
        if self.p.pressure_law == "local":
            pressure_drop = self.laplace*(free[a]**(-1/3)-free[b]**(-1/3))
        else:
            head = self.continuous_pressure(free, self.contact_rho, self.net.g)
            pressure_drop = head[a]-head[b]
        donor = np.where(pressure_drop >= 0., a, b)
        sink = np.where(pressure_drop >= 0., b, a)
        want = dt*conductance*np.abs(pressure_drop)
        n = len(free)
        total = np.bincount(donor, want, minlength=n)
        available = np.maximum(0., free+native_delta[:, 0])
        limit = np.divide(available, total, out=np.ones(n), where=total>0.)
        amount = want*np.minimum(1., limit[donor])
        updated = fluid+native_delta
        concentration = (updated[:, 1]+film_floor)/(updated[:, 0]+film_floor)
        salt = amount*concentration[donor]
        delta = np.column_stack([
            np.bincount(sink, values, minlength=n)-np.bincount(donor, values, minlength=n)
            for values in (amount, salt)
        ])
        return delta, np.copysign(amount, pressure_drop), float(limit.min(initial=1.))

    def ranked_routes(self, g, edges, safe, inverse_mobility, free, clear, count):
        """Pick one minimum-resistance dry relay per donor, then rank their flux."""
        wet = (free>=WET)&(clear>=MARGIN)
        if wet.sum()<2:
            return None, []
        target = int(np.argmax(np.where(wet, free, -1.)))
        traversable = free<WET
        traversable[target] = True
        a,b = edges.T
        use = safe&traversable[a]&traversable[b]
        graph = coo_matrix((inverse_mobility[use], (a[use],b[use])), shape=(len(free),)*2).tocsr()
        distance,parent = dijkstra(graph+graph.T, directed=False, indices=target, return_predecessors=True)
        index = {tuple(sorted(edges[i])):int(i) for i in np.flatnonzero(use)}
        head = np.zeros(len(free))
        if self.p.pressure_law == "local":
            head[wet] = self.laplace*free[wet]**(-1/3)-self.laplace*free[target]**(-1/3)
        else:
            pressure = self.continuous_pressure(free, self.contact_rho, g)
            head[wet] = pressure[wet]-pressure[target]
        best = {}
        for e in np.flatnonzero(safe&(wet[a]^wet[b])):
            donor, relay = (a[e],b[e]) if wet[a[e]] else (b[e],a[e])
            if head[donor]<=0. or not np.isfinite(distance[relay]):
                continue
            rate = head[donor]/(inverse_mobility[e]+distance[relay])
            item = (float(rate), int(e), int(relay))
            if donor not in best or item>best[donor]:
                best[donor] = item
        paths = []
        for donor, (_, first, relay) in sorted(best.items(), key=lambda x:x[1], reverse=True)[:count]:
            chain = [first]
            while relay!=target:
                prev = parent[relay]
                chain.append(index[tuple(sorted((relay,prev)))])
                relay = prev
            paths.append((g.pairs[donor], chain))
        return g.pairs[target], paths

    def rates(self, g, fluid, free, pressure, mobility, clearance, row, stress, seal, dt):
        """Native exchange, film routes and (scaffolding) external donor water."""
        p = self.p
        net = self.net
        bulk = fluid if net.bank is None else fluid-net.held
        delta,bath,q,limit = self.native_rates(g,bulk,free,pressure,mobility,clearance,row,stress,seal,dt)
        self.native_budget += bath
        if net.bank is None:
            return delta,bath,q,limit
        edges,mobility,dry,h,pf,source = net.state(free,clearance,self.contact_rho)
        native_delta = delta
        extra,amount,limiter = self.film_exchange(edges,mobility,free,bulk,native_delta,FILM,dt)
        feed = None
        if p.external_donor_supply:
            feed = feed_pockets(extra,bulk+native_delta,FILM,p.donor_fraction)
            donors = feed[:,0]>0.
            if donors.any():
                assert (free[donors]>=WET).all()
            if p.donor_maintenance:
                water = np.where(donors,np.maximum(0.,-native_delta[:,0]),0.)
                updated = bulk+native_delta
                c = (updated[:,1]+FILM)/(updated[:,0]+FILM)
                feed += np.column_stack((water,water*c))
                self.native_support += float(water.sum())
        net.net_step = extra[:,0]
        net.dry_step = float(dry@np.abs(amount))
        self.film_water += float(np.abs(amount).sum())
        self.lowest_film_limiter = min(self.lowest_film_limiter,limiter)
        delta += extra
        rank_tick = np.floor(2.*net.age+1e-9)/2.
        # Integrate existing films using their old geometry and release the
        # remaining liquid when the route list is renewed for the next step.
        net.change(h,pf,source,free,bulk,delta,FILM,dt)
        if rank_tick>self.last_rank:
            lead,paths = self.ranked_routes(g,g.edge,net.safe,net.inverse_mobility,free,clearance,p.route_cap)
            if paths:
                self.plan = [(donor,[net.keys[e] for e in chain]) for donor,chain in paths]
                before = net.inventory
                net.configure()
                self.released += max(0.,before-net.inventory)
            self.choices.append(dict(t=float(net.age), lead=lead, renewed=bool(paths),
                                     paths=len(self.plan), intact=net.connected_routes))
            self.last_rank = rank_tick
        self.balance = np.maximum(self.balance,abs(delta.sum(axis=0)-bath))
        if feed is None:
            return delta,bath,q,limit
        assert np.all(feed>=0.)
        used = np.flatnonzero(feed[:,0])
        if len(used):
            total = feed.sum(axis=0)
            self.injected += total
            delta += feed
            bath = bath+total
            self.highest_rate = max(self.highest_rate,float(total[0])/dt)
            self.max_donors = max(self.max_donors,int(len(used)))
            if self.first_feed is None:
                self.first_feed = net.age
            for i in used:
                name = g.pairs[i]
                self.donor_water[name] = self.donor_water.get(name,0.)+float(feed[i,0])
        self.balance = np.maximum(self.balance,abs(delta.sum(axis=0)-bath))
        return delta,bath,q,limit

    # -- one developmental step of hydraulics ------------------------------------------
    def hydraulics(self, t, normals, offsets, g, fluid, stress, supply, load, rho, seal, dt):
        if not self.angle_switched and t>=self.p.activate:
            assert t==self.p.activate
            self.activate(g,normals)
        if self.observer is not None:
            self.observer(float(t), g, supply, load, rho, seal)
        if self.is_lens:
            return self.lens_step(t, g, fluid, stress, supply, rho, seal, dt)
        self.contact_rho = rho
        net = self.graph(g,normals,offsets)
        budget = np.zeros(2)
        minimum_limiter = 1.
        maximum_crossing = 0
        row = dict(supply=supply,load=load)
        for k in range(round(dt/self.small)):
            age = t+k*self.small
            owned = fluid[:,0]
            free,store,clear,width,area,mobility,rim,error = net.recover(owned,age)
            p = self.driver(g,owned,free,rho)
            wet = free>=WET
            maximum_crossing = max(maximum_crossing,int((wet & (clear<=0.)).sum()))
            delta,b,q,limit = self.rates(g,fluid,free,p,mobility,clear,row,stress,seal,self.small)
            self.record(age,net,owned,free,clear)
            net.advance(free,p,area,self.small)
            fluid = fluid+delta
            budget += b
            if fluid[:,0].min() < -1e-12 or fluid[:,1].min()<=-FILM or not np.isfinite(fluid).all():
                raise ValueError(("Invalid fluid state",self.p.seed,self.p.dt,age))
            fluid[:,0] = np.maximum(0.,fluid[:,0])
            stress += -expm1(-self.small/.8)*(1.-supply-stress)
            self.storage_balance = max(self.storage_balance,float(error))
            minimum_limiter = min(minimum_limiter,limit)
        free,*_,err = net.recover(fluid[:,0],t+dt)
        self.storage_balance = max(self.storage_balance,float(err))
        self.cached_free = free
        self.modes,self.blocked = net.export()
        self.failures.extend(net.failures)
        return fluid,stress,budget,minimum_limiter,maximum_crossing

    def record(self, t, net, owned, free, clear):
        for i in np.flatnonzero(net.net_step):
            key = net.g.pairs[i]
            self.directed_inflow[key] = self.directed_inflow.get(key, 0.)+float(net.net_step[i])
        if t >= RECORD_START and (t >= TAIL_START or abs(2*t-round(2*t))<1e-9):
            row = self.individual(net.g, t, owned, free, clear, free>=WET)
            if abs(2*t-round(2*t))<1e-9:
                self.trace.append(row)
            if t >= TAIL_START:
                self.individual_tail.append(row)

    def individual(self, g, t, owned, free, clear, wet):
        i = int(np.argmax(np.where(wet, free, 0.)))
        row = dict(t=t, label=g.pairs[i] if wet[i] else None,
                   share=float(free[i]/max(owned.sum(), 1e-30)) if wet[i] else 0.,
                   clearance=float(clear[i]) if wet[i] else None, wet=int(wet.sum()),
                   water=float(owned.sum()), free=float(free[i]) if wet[i] else 0.)
        if self.p.persistent_compartments:
            row["physical_label"] = row["label"]
            row["label"] = self.registry.identity(row["label"])
            row["independent"] = (tuple(row["physical_label"]) in self.registry.ghosts
                                  if row["physical_label"] else False)
        return row

    # -- lens-law water model --------------------------------------------------------------
    def ambient_pa(self, total_um3):
        """Envelope back-pressure (the archived envelope term), Pa."""
        p = self.p
        if p.envelope_law == "shell":
            return shell_pressure(total_um3, p.dry_radius_um, p.envelope_tension_pa_um, p.envelope_area_modulus_pa_um)
        return p.pressure_unit_pa*p.envelope_stiffness*max(total_um3/self.water-p.envelope_slack, 0.)

    def lens_pressure(self, water, rho):
        """Pocket pressure in Pa for pocket water in model units (zero where unopened)."""
        p = self.p
        tension = 1. if rho is None else 1.+p.identity_tension*rho
        opened = water > 0.
        local = tension*self.laplace*np.where(opened, np.maximum(water, 1e-300), 1.)**(-1./3.)
        return np.where(opened, local, 0.)+self.ambient_pa(float(water.sum())*self.water)

    def pump_level(self, seconds):
        """Pump stall pressure (Pa) at ``seconds`` after ``activate``."""
        p = self.p
        return p.pump_stall_pa*min(max(seconds/p.pump_ramp_s, 0.), 1.)

    def pump_capacity(self):
        """Supply limit for the water solver (um^3/s as a function of seconds), ramping with the pump; None if off."""
        p = self.p
        if p.pump_capacity_um3_s <= 0.:
            return None
        return lambda seconds: p.pump_capacity_um3_s*self.pump_level(seconds)/p.pump_stall_pa

    def lens_network(self, g, supply, rho, seal):
        p = self.p
        scale = p.length_um_per_unit(g.dry_volume)
        kinds = lens.contact_kinds(g.pairs, g.rim)
        factor = float(ref.smoothstep01((seal-ref.S_SEAL)/ref.DELTA_S_SEAL))
        spread = np.ones(len(g.pairs))
        if p.seed_spread > 0.:
            for i, pair in enumerate(g.pairs):
                if pair not in self.seed_cache:
                    self.seed_cache[pair] = lens.seed_deviate(p.seed, pair)
                spread[i] = np.exp(p.seed_spread*self.seed_cache[pair])
        net = lens.LensNetwork.build(
            g.areas*scale**2, g.xyz*scale, g.edge, g.length*scale, lens.pump_gate(p.pump_gate, kinds, supply, factor),
            1.+p.identity_tension*rho, lp=p.membrane_lp_um_s_pa, gap_um=p.gap_nm*1e-3, viscosity=p.viscosity_pa_s,
            tension_pa_um=self.tension, angle=np.deg2rad(p.cap_angle_deg), seed_radius_um=p.seed_radius_um,
            seed_scale=spread, barrier=np.where(kinds == 2, p.junction_barrier, 1.))
        return net, kinds

    def account(self, solver, entered, left):
        """Compare one hydraulic step's volume change with the solver's separately integrated ledger.

        The ledger integrates membrane flux by quadrature and counts seed water at opening and closure; it
        never reads the volume update, so a wrong update shows up as a residual.
        """
        book, own = self.lens_ledger, solver.ledger
        for key in ("influx", "efflux", "seed_filled", "closed_removed"):
            book[key] += own[key]/self.water
        change = (left-entered)/self.water
        miss = change-(own["influx"]+own["efflux"]+own["seed_filled"]-own["closed_removed"])/self.water
        book["volume_change"] += change
        book["residual"] += miss
        book["residual_abs"] += abs(miss)
        book["residual_step_max"] = max(book["residual_step_max"], abs(miss))
        book["exchange_residual"] = max(book["exchange_residual"], own["exchange_residual"])

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        """One outer step of the lens model: fluid[:, 0] is pocket water (zero = unopened); no salt."""
        p = self.p
        self.contact_rho = rho
        self.lens_age = float(t+dt)
        stress = stress-expm1(-dt/.8)*(1.-supply-stress)
        budget = np.zeros(2)
        fluid = fluid.copy()
        if t+dt <= p.activate:
            self.cached_free = fluid[:, 0]
            return fluid, stress, budget, 1., 0
        net, kinds = self.lens_network(g, supply, rho, seal)
        before = float(fluid[:, 0].sum())
        volume = fluid[:, 0]*self.water
        small = (volume > 0.) & (volume <= net.seed)       # remap fragments at or below seed size close
        self.lens_dropped += float(volume[small].sum())/self.water
        volume = np.where(small, 0., volume)
        solver = lens.LensHydraulics(net, self.pump_level, self.ambient_pa, p.lens_rtol, self.pump_capacity())
        start = (t-p.activate)*self.clock
        entered = float(volume.sum())
        volume, status = solver.advance(volume, start, start+dt*self.clock, breaks=(0., p.pump_ramp_s))
        self.account(solver, entered, float(volume.sum()))
        if status != "completed":
            self.lens_status.add(status)
        fluid[:, 0] = volume/self.water
        fluid[:, 1] = 0.
        budget[0] = float(fluid[:, 0].sum())-before
        self.native_budget += budget
        for when, what, i in solver.events:
            self.lens_events.append(dict(t=p.activate+when/self.clock, event=what, pair=list(g.pairs[i]),
                                         kind=int(kinds[i]), radius=float(np.linalg.norm(g.xyz[i]))))
        water = fluid[:, 0]
        opened = water > 0.
        clear = g.clearance(g.radius(water))
        crossing = int((opened & (clear <= 0.)).sum())
        row = dict(t=float(t+dt), open=int(opened.sum()), water=float(water.sum()), crossing=crossing,
                   level_pa=self.pump_level((t+dt-p.activate)*self.clock), label=None, share=0.)
        if opened.any():
            i = int(np.argmax(water))
            row.update(label=list(g.pairs[i]), share=float(water[i]/water.sum()), kind=int(kinds[i]),
                       radius=float(np.linalg.norm(g.xyz[i])), clearance=float(clear[i]),
                       pressure_pa=float(self.lens_pressure(water, rho)[i]))
        self.lens_trace.append(row)
        self.cached_free = water
        return fluid, stress, budget, 1., crossing

    def lens_readout(self, g, fluid):
        water = fluid[:, 0]
        opened = water > 0.
        total = float(water.sum())
        clear = g.clearance(g.radius(water))
        out = dict(water=total, wet=int(opened.sum()), pools=int(opened.sum()), share=0., pocket_centroid=None,
                   pocket_axis=None, lead_clearance=None, crossing=int((opened & (clear <= 0.)).sum()), lead=[],
                   graph_contacts=len(g.pairs), apertures=0, new_wet_pairs=[])
        if opened.any():
            i = int(np.argmax(water))
            out.update(share=float(water[i]/total), pocket_centroid=g.xyz[i].tolist(), pocket_axis=1.,
                       lead_clearance=float(clear[i]), lead=[g.pairs[i]])
        return out, {g.pairs[k] for k in np.flatnonzero(opened)}, set()

    # -- cell motion --------------------------------------------------------------------
    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        def pressure(v, contrast):
            return self.driver(contact, v, self.cached_free, contrast)
        output = move_cells(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt,
                            dry_volume, pressure)
        if self.p.persistent_compartments:
            self.registry.advect(np.linalg.solve(current_affine, output[3]))
        self.bounds = output[2]
        return output

    # -- hooks overridden by the pocket-body model (embryo/pocket_body.py) --------------
    def regraph(self, graph, fluids, sites, fit, bounds, addresses, dry_volume):
        """Contact graph of the current geometry and the pocket water carried onto it."""
        new = extract(sites, fit, bounds, addresses, dry_volume, self.cap)
        fluids, loss = self.remap(graph, new, fluids)
        return new, fluids, loss, fit

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        """Divide the cells of ``batch`` and refit the geometry.  Returns the new addresses, sites, volumes,
        amounts, rates, polarity and fit."""
        out = split(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, self.p.cue)
        return (*out, solve_geometry(out[1], out[2], normals, offsets))

    def contact_contrast(self, rho, graph):
        return rho[graph.cells].mean(axis=1)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        """Advance the regulatory network one step.  Returns the network used for read-out, the cells'
        amounts, the reaction integrals and the ligand held outside the cells' own sites (none here)."""
        n = len(vols)
        net = kinetics(vols, rates, g, capacity, **self.grn_options)
        packed = np.r_[amounts.T.ravel(), reaction]
        _, trajectory = ref.integrate_grn_interval(net, packed, t, dt, None, clock)
        return net, trajectory[:-3,-1].reshape(3,n).T, trajectory[-3:,-1], 0.

    def signal(self, sites, fit, vols, graph, unit, fluids):
        return signal_network(sites, fit, vols, graph, unit*self.p.cavity_ligand_capacity,
                              fluids[:,0] if fluids is not None else None)

    # -- remap of pocket water onto a new contact graph ------------------------------
    def remap(self, source, dest, values):
        if self.p.persistent_compartments and self.angle_switched and source is not None:
            placed, lost = self.persistent_remap(source, dest, values)
        else:
            placed, lost = self.allocator(source, dest, values)
        self.liquid_end = placed.sum(axis=0)
        self.released_at_remap += lost
        return placed, lost

    def persistent_remap(self, source, dest, values):
        r = self.registry
        for key in source.pairs:
            r.identity(key)
        original_names = set(dest.pairs)
        renamed = {}
        for i,key in enumerate(source.pairs):
            if key in r.ghosts: continue
            if key not in original_names and values[i,0]>=WET:
                renamed[key] = r.add(source,i,values,self.net.age)
                for ledger in (self.directed_inflow,self.donor_water):
                    if key in ledger:
                        value = ledger.pop(key)
                        ledger[renamed[key]] = ledger.get(renamed[key],0.)+value
        r.augment(dest,self.bounds[0],self.bounds[1]/R0)
        names = source.pairs
        source.pairs = [renamed.get(key,key) for key in names]
        try:
            placed,lost = self.allocator(source,dest,values)
        finally:
            source.pairs = names
        before = values.sum(axis=0)
        err = float(abs(placed.sum(axis=0)+lost-before).max(initial=0.))
        r.max_error = max(r.max_error,err)
        self.persistent_residual = max(self.persistent_residual,err,self.allocator.max_residual)
        return placed,lost

    # -- pocket readout at the end of a developmental step -----------------------------
    def readout(self, t, normals, offsets, g, fluid, previous_wet, previous_links):
        if self.is_lens:
            return self.lens_readout(g, fluid)
        net = self.graph(g,normals,offsets)
        free,store,clear,width,area,mobility,rim,error = net.recover(fluid[:,0],t)
        self.modes,self.blocked = net.export()
        self.storage_balance = max(self.storage_balance,float(error))
        self.failures.extend(net.failures)
        wet = free>=WET
        open_edge = (width>=WIDTH)&(area>=AREA)&(rim>=MARGIN)&wet[g.edge].all(axis=1)
        labels = groups(g,open_edge)
        totals = np.bincount(labels,np.where(wet,fluid[:,0],0.))
        members = np.flatnonzero(wet & (labels==totals.argmax()))
        water = float(fluid[:,0].sum())
        share = float(totals.max()/max(water,1e-30))
        center = None
        axis = safe = None
        if len(members):
            mass = fluid[members,0]
            center = np.average(g.xyz[members],axis=0,weights=mass)
            delta = g.xyz[members]-center
            moment = (delta.T*mass)@delta/mass.sum()
            moment += np.eye(3)*np.average(g.radius(free[members])**2,weights=mass)/5.
            eig = np.linalg.eigvalsh(moment)
            axis = float(np.sqrt(eig[-1]/eig[0]))
            local = open_edge & (labels[g.edge[:,0]]==labels[members[0]])
            safe = float(min(clear[members].min(),rim[local].min(initial=np.inf)))
        wet_keys = {g.pairs[k] for k in np.flatnonzero(wet)}
        links = {net.keys[k] for k in np.flatnonzero(open_edge)}
        mergers = [edge for edge in sorted(links-previous_links) if set(edge)<=previous_wet]
        lead = [g.pairs[k] for k in members]
        out = dict(water=water,wet=int(wet.sum()),pools=int(np.count_nonzero(totals)),share=share,
                   pocket_centroid=center.tolist() if center is not None else None,
                   pocket_axis=axis,lead_clearance=safe,crossing=int((wet & (clear<=0.)).sum()),
                   lead=lead,graph_contacts=len(g.pairs),apertures=int(open_edge.sum()),new_wet_pairs=mergers)
        return out,wet_keys,links

    # -- diagnostics ------------------------------------------------------------------
    def save_fixture(self, kind, net, owned, free, edges, graph=False, asked=None):
        """Archived diagnostic: the first four infeasible-slit fixtures (off unless fixture_dir)."""
        if self.p.fixture_dir is None or len(self.fixtures)>=4:
            return
        folder = Path(self.p.fixture_dir)
        folder.mkdir(parents=True, exist_ok=True)
        g = net.g
        if graph:
            data = {name:getattr(g,name) for name in ("cells","xyz","normals","areas","rim","edge","length",
                                                       "z","d","outer_base","outer_slope","dry_volume")}
            data["pairs"] = np.asarray(g.pairs)
            data.update(owned=owned,free=free,solve_edges=edges,lift=net.lift.copy(),
                        outer_normals=net.normals,outer_offsets=net.offsets*R0)
            np.savez_compressed(folder/f"graph-{self.p.dt:g}-{len(self.fixtures)}.npz",**data)
            return
        fixture = folder/f"{self.p.dt:g}-{len(self.fixtures)}.npz"
        np.savez_compressed(fixture,owned=owned,free=free,edges=edges,lift=asked,all_lift=net.lift,
                            xyz=g.xyz,normals=net.normals,offsets=net.offsets*R0)
        self.fixtures.append(str(fixture.name))

    # -- the developmental run ------------------------------------------------------------
    def run(self, *, restart=None, capture=None, after_division=None):
        """Advance development through ``end``.

        An optional capture pair ``(time, callback)`` exposes the loop state just
        before the step beginning at that time. The callback must copy the state
        and the model's mutable fields together if it will keep them. A restart
        receives that loop state and the caller restores the matching model fields.
        """
        prm = self.p
        seed, dt, end = prm.seed, prm.dt, prm.end
        cap = self.cap
        clock = (("Radau", 1.e-8, 1.e-10) if dt==COARSE else ("BDF", 1.e-9, 1.e-11)) \
            if prm.grn_clock is None else (str(prm.grn_clock[0]), float(prm.grn_clock[1]), float(prm.grn_clock[2]))
        plan, schedule = division_schedule(seed, prm.extra_division_rounds)
        sites = np.zeros((1,3))
        affine, strain = EYE.copy(), np.zeros((3,3))
        normals, offsets, _ = envelope(strain, 0.)
        addresses = [""]
        vols = np.array([ref.V_CELLS_TOT])
        rates = np.array([[ref.Q_TOT, ref.U_TOT]])
        pol = np.zeros(1)
        fit = solve_geometry(sites, vols, normals, offsets)
        dry_volume = fit["v_env"]
        unit = dry_volume * VUNIT_FRACTION
        net = kinetics(vols, rates, np.zeros((1,1)), CFG["eta"]*vols)
        y = net.kinetics.uniform()
        nstar, gstar = y[:2]
        y[2] = ref.F_INIT
        n = 1
        amounts = net.amounts(y).reshape(3,n).T
        initial_ligand = float(amounts[0,2])
        reaction = np.zeros(3)
        graph = None
        fluids = None
        stress = None
        water_budget = np.zeros(2)
        remap_lost = np.zeros(2)
        budget_err = np.zeros(2)
        ligand_err = 0.
        min_limiter = 1.
        max_vol = 0.
        max_face = 0.
        peak_crossing = 0
        snapshots = []
        self.snapshots = snapshots           # kept on the model so a run that fails can still be read
        wet_prev, links_prev = set(), set()
        families = []
        clock_log = []
        first_wet = None
        first_open = None
        start = 0.
        state_keys = ("sites", "affine", "strain", "normals", "offsets", "addresses", "vols", "rates", "pol",
                      "fit", "dry_volume", "unit", "net", "amounts", "initial_ligand", "reaction", "graph",
                      "fluids", "stress", "water_budget", "remap_lost", "budget_err", "ligand_err", "min_limiter",
                      "max_vol", "max_face", "peak_crossing", "snapshots", "wet_prev", "links_prev", "families",
                      "clock_log", "first_wet", "first_open")
        if restart is not None:
            start = restart["t"]
            if not self.is_lens or not 0. < start < end:
                raise ValueError("A developmental restart requires an interior step boundary in the lens model")
            if restart["seed"] != seed or tuple(restart["clock"]) != clock:
                raise ValueError("The restart requires the original history and chemistry solver")
            (sites, affine, strain, normals, offsets, addresses, vols, rates, pol, fit, dry_volume, unit, net,
             amounts, initial_ligand, reaction, graph, fluids, stress, water_budget, remap_lost, budget_err,
             ligand_err, min_limiter, max_vol, max_face, peak_crossing, snapshots, wet_prev, links_prev, families,
             clock_log, first_wet, first_open) = (restart[key] for key in state_keys)
            self.snapshots = snapshots
            n = len(addresses)
        times = sorted(set(np.arange(round(end/dt)+1)*dt) | {t for t in schedule if t < end})
        if restart is not None:
            times = [start, *(t for t in times if start < t <= end)]
        if capture is not None and capture[0] not in times[:-1]:
            raise ValueError("Capture time must be a scheduled step boundary")
        for t, t_end in zip(times[:-1], times[1:]):
            if capture is not None and t == capture[0]:
                current = locals()
                loop = {key: current[key] for key in state_keys}
                capture[1](dict(loop, t=float(t), seed=seed, clock=clock))
                del current, loop
            step_dt = float(t_end-t)
            wave_batch = schedule.get(t)
            if wave_batch is not None:
                wave, batch = wave_batch
                if wave == 5:
                    before = net.kinetics.classify(net.concentrations(amounts.T.ravel()))
                    for a in batch:
                        i = addresses.index(a)
                        families.append(dict(mother=a, time=t, label=int(before[i]),
                                             inner=bool(fit["walls"][i] <= 1e-7), continued=True, birth=False))
                addresses, sites, vols, amounts, rates, pol, fit = self.divide(
                    plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
                n = len(addresses)
                if after_division is not None:
                    after_division(float(t), addresses, fit)
                if wave == 5:
                    bare = kinetics(vols, rates, np.zeros((n,n)), CFG["eta"]*vols)
                    lab = bare.kinetics.classify(bare.concentrations(amounts.T.ravel()))
                    for family in families[-len(batch):]:
                        parent = family["mother"]
                        ix = [addresses.index(parent+s) for s in ("0","1")]
                        family["birth"] = bool(family["label"] != 0 and np.all(lab[ix] == family["label"]))
                        family["continued"] = family["birth"]
                clock_log.append(dict(t=t, cells=n))
                if n >= 16:
                    new_graph, fluids, loss, fit = self.regraph(graph, fluids, sites, fit, (normals, offsets),
                                                                addresses, dry_volume)
                    remap_lost += loss
                    supply, _ = supply_load(new_graph, affine, n)
                    stress = 1. - supply if graph is None else stress[cdist(new_graph.xyz, graph.xyz).argmin(axis=1)]
                    graph = new_graph

            if t >= 4.5:
                pol = ref.advance_polarity(pol, fit["areas"], fit["walls"], step_dt)
            seal, _ = ref.compute_tj_continuity(fit["areas"], fit["walls"], pol)
            rho = np.tanh(np.log(np.maximum(amounts[:,0]/vols,1e-12)/nstar)
                          - np.log(np.maximum(amounts[:,1]/vols,1e-12)/gstar))
            drive = rho if prm.identity_feedback else np.zeros_like(rho)

            if graph is not None:
                supply, load = supply_load(graph, affine, n)
                if first_open is None and np.any(load > 1. - .85*stress):
                    first_open = [float(t), n]
                fluids, stress, b, limiter, crossed = self.hydraulics(
                    float(t), normals, offsets, graph, fluids, stress, supply, load,
                    self.contact_contrast(drive, graph), seal, step_dt)
                min_limiter = min(min_limiter, limiter)
                water_budget += b
                peak_crossing = max(peak_crossing, crossed)
            with site_gradient(self.p.gradient_device):
                sites, fit, bounds, affine = self.move(sites, vols, fit, affine, strain, graph, fluids, drive, pol,
                                                       step_dt, dry_volume)
            normals, offsets = bounds
            max_vol = max(max_vol, float(fit["rel_vol_err"]))
            max_face = max(max_face, float(fit["recip_err"]))
            if graph is not None:
                updated, fluids, loss, fit = self.regraph(graph, fluids, sites, fit, bounds, addresses, dry_volume)
                remap_lost += loss
                stress = stress[cdist(updated.xyz, graph.xyz).argmin(axis=1)]
                graph = updated
                result, wet_prev, links_prev = self.readout(float(t_end), normals, offsets, graph, fluids,
                                                            wet_prev, links_prev)
                if first_wet is None and result["wet"]:
                    first_wet = [float(t_end), n]
                peak_crossing = max(peak_crossing, result["crossing"])
                budget_err = np.maximum(budget_err, abs(fluids.sum(axis=0)+remap_lost-water_budget))
            else:
                result = dict(water=0., wet=0, pools=0, share=0., pocket_centroid=None, pocket_axis=None,
                              lead_clearance=None, crossing=0, lead=[], graph_contacts=0, apertures=0,
                              new_wet_pairs=[])
            g, capacity = self.signal(sites, fit, vols, graph, unit, fluids)
            if prm.ligand_exchange != 1.:
                g = g*prm.ligand_exchange
            sealed = float(ref.smoothstep01((seal-ref.S_SEAL)/ref.DELTA_S_SEAL))
            if prm.ligand_exchange_gate == "seal":
                g = g*sealed
            elif prm.ligand_exchange_gate != "none":
                raise ValueError(f"Unknown ligand exchange gate {prm.ligand_exchange_gate!r}")
            self.grn_options = {}
            if prm.gene_time_scale != 1.:
                self.grn_options["tau_g"] = CFG["tau_g"]*prm.gene_time_scale
            if prm.gene_rate_scale != 1.:
                self.grn_options["gene_rate_scale"] = prm.gene_rate_scale
            if prm.ligand_leak != 0.:
                outer = fit["walls"][:n]/(fit["areas"][:n, :n].sum(axis=1)+fit["walls"][:n])
                self.grn_options["decay"] = CFG["theta"]*(1.+prm.ligand_leak*(1.-sealed)*outer)
            timestamp = round(float(t_end), 8)
            self.grn_addresses = addresses
            net, amounts, reaction, pooled = self.grn_step(vols, rates, g, capacity, amounts, reaction, t, step_dt, clock)
            ligand_err = max(ligand_err, abs(amounts[:,2].sum() + pooled - initial_ligand - reaction[0] + reaction[1]
                                             + reaction[2]))
            rec = marker_readout(net, amounts, fit, addresses)
            for family in families:
                parent = family["mother"]
                daughters = [k for k, a in enumerate(addresses) if a.startswith(parent)]   # all descendants
                family["continued"] &= all(rec["labels"][k] == family["label"] for k in daughters)
            snapshots.append(dict(t=timestamp, n=n, seal=float(seal), env_axis=float(fit["env_axis_ratio"]),
                                  cell_axis=float(fit["cells_axis_ratio"]), cap_total=float(capacity.sum()),
                                  contact_conductance=float(g.sum()/2), marker_tension_spread=float(np.ptp(rho)),
                                  **result, **rec))
        if max(budget_err) >= 1e-8 or ligand_err >= 1e-7 or max_vol >= 1e-8 or max_face >= 1e-10:
            raise ValueError(("Conservation", budget_err, ligand_err, max_vol, max_face))
        final = snapshots[-1]
        last_inner = dict(zip(final["addresses"], final["inner"]))
        last_labels = dict(zip(final["addresses"], final["labels"]))
        for family in families:
            parent = family["mother"]
            family["final_inner"] = all(v for a, v in last_inner.items() if a.startswith(parent))
            family["final_match"] = family["label"] != 0 and all(v == family["label"] for a, v in last_labels.items()
                                                                 if a.startswith(parent))
        qualified = [f for f in families if f["inner"] and f["final_inner"] and f["label"] != 0]
        return self.finish(dict(seed=seed, dt=dt, clock=list(clock), first_open=first_open,
                                first_wet=first_wet, max_crossing=peak_crossing, envelope_vol_error=max_vol,
                                reciprocity=max_face, max_ligand_error=float(ligand_err),
                                water_salt_error=budget_err.tolist(), remap_loss=remap_lost.tolist(),
                                limiter=min_limiter, families=qualified, all_families=families, division=clock_log,
                                snapshots=snapshots), sites/R0, affine)

    def finish(self, result, sites, affine):
        p = self.p
        if self.is_lens:
            result.update(params=asdict(p), lens_events=self.lens_events, lens_trace=self.lens_trace,
                          lens_dropped_pl=self.lens_dropped*self.water_pl,
                          lens_ledger_pl={k: (v if k == "exchange_residual" else v*self.water_pl)
                                          for k, v in self.lens_ledger.items()}, lens_status=sorted(self.lens_status),
                          reallocated_pl=float(self.allocator.retained[0])*self.water_pl,
                          retaining_remap_events=self.allocator.events)
            self.sites, self.affine = sites, affine
            return result
        net = self.net
        last = self.individual(net.g, p.end, net.last_owned, net.last_free, net.last_clear, net.last_free>=WET)
        rows = [*self.individual_tail, last]
        error = self.liquid_end+self.released_at_remap-self.native_budget-self.injected
        np.testing.assert_allclose(error,0.,rtol=0.,atol=1e-10)
        if net.bank is not None:
            assert abs(self.charged-self.released-net.inventory)<1e-10
        assert self.storage_balance<1e-9 and max(self.balance)<1e-12 and result["snapshots"][-1]["t"]==p.end
        if p.end > TAIL_START:
            assert len(rows)==round((p.end-TAIL_START)/self.small)+1
        label = last["label"]
        winner = (lambda key: self.registry.identity(key)==label) if p.persistent_compartments else (
            lambda key: tuple(key)==tuple(label) if label else False)
        result.update(
            params=asdict(p), hydraulic_dt=self.small, final_bulk=last, trace=[*self.trace,last], tail=rows,
            choices=self.choices, neck_failures=self.failures, storage_error=self.storage_balance,
            final_stored_pl=(net.inventory if net.bank is not None else 0.)*self.water_pl,
            charged_pl=self.charged*self.water_pl, released_pl=self.released*self.water_pl,
            gross_flow_pl=self.film_water*self.water_pl, exchange_error=self.balance.tolist(),
            reallocated_pl=float(self.allocator.retained[0])*self.water_pl,
            # Archived convention: with persistent compartments this key held the compartment events.
            remap_events=self.registry.events if p.persistent_compartments else self.allocator.events,
            retaining_remap_events=self.allocator.events,
            # Archived persistent remap reported max(own budget error, retaining-remap residual).
            remap_error=self.persistent_residual if p.persistent_compartments else self.allocator.max_residual,
            external_pl=float(self.injected[0])*self.water_pl, first_feed=self.first_feed,
            native_net_water_pl=float(self.native_budget[0])*self.water_pl,
            native_support_pl=self.native_support*self.water_pl, max_donors=self.max_donors,
            peak_supply_rate_pl_per_unit=self.highest_rate*self.water_pl,
            liquid_end=self.liquid_end.tolist(), externally_added=self.injected.tolist(),
            native_budget=self.native_budget.tolist(), source_balance_error=error.tolist(),
            projections=self.projections, unconstrained_solves=self.unconstrained_solves,
            projection_error=self.project_error, min_projection_factor=self.min_factor,
            projection_events=self.events, projection_fixtures=self.fixtures,
            persistent_events=self.registry.events, independent_count=len(self.registry.ghosts),
            independent_final=(tuple(label) in self.registry.ghosts) if label else False,
            former_map=[[key,value] for key,value in self.registry.former.items()],
            net_to_final_pl=sum(v for key,v in self.directed_inflow.items() if winner(key))*self.water_pl,
            external_to_final_pl=sum(v for key,v in self.donor_water.items() if winner(key))*self.water_pl,
            compartment_remap_error=self.registry.max_error)
        result["identity_map"] = [[key,value] for key,value in self.registry.identities.items()]
        self.sites, self.affine = sites, affine
        return result


def run(params: LiveCavityParams | None = None):
    """Run the live cavity model and return its result dictionary."""
    if params is not None and params.body_fraction is not None:
        from embryo.pocket_body import BodyCavity
        return BodyCavity(params).run()
    return LiveCavity(params).run()


def digest(result, keys=("snapshots", "tail", "final_bulk", "liquid_end", "externally_added", "native_budget")):
    """SHA-256 of the JSON form of the reproduction keys."""
    import json
    text = json.dumps({k: result[k] for k in keys}, sort_keys=True, allow_nan=False)
    return hashlib.sha256(text.encode()).hexdigest()
