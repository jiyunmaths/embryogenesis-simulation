"""Screen full-filling mouse blastocyst mechanics against the stage-64 inside census."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import time
import traceback
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from benchmarks import early_clock_division as early
from benchmarks import early_clock_lineage as pairs
from benchmarks import inner_expulsion_pilot as records
from embryo import live_cavity as lc, pocket_body as pb
from embryo.regulation import RegulatoryNetwork

OUT = early.BENCH / "mouse-blastocyst-mechanics-v1"
PROTOCOL = early.ROOT / "docs/mouse_blastocyst_mechanics_campaign.md"
PAIRED_PROTOCOL = early.ROOT / "docs/mouse_blastocyst_paired_protocol.md"
DT = .125
CORTEX = {"area3": 3., "area8": 8., "area16": 16., "area8tangent": 8., "area16tangent": 16.,
          "area8program": 8., "area8wider": 8., "area8localgrowth": 8., "area8clearseed": 8., "area8junctions": 8.,
          "area8anchor": 8., "area8cohesive": 8., "area8cohesiveclear": 8., "area8size": 8., "area8backload": 8.,
          "area8outerradial": 8., "area8outerradialsize": 8.}
ARMS = ("base", *CORTEX, "tangent")
OBSERVATION = {"control_live_embryos": 4, "initial_total": 32, "initial_inside_mean": 11.,
               "late_total": 62, "late_inside_mean": 22., "simulation_stage": 64}
INSIDE = 1e-7
EXPRESSION_LEVELS = (.5, .75, 1.)
UNIFORM_MARKERS = RegulatoryNetwork(np.ones((1, 1)), alpha=lc.CFG['alpha'], K=lc.CFG['K']).uniform()[:2]
MATURATION_IMBALANCE = .75


def apical_activation(state):
    x = np.clip((state - .15) / .70, 0., 1.)
    return x**2 * (3. - 2. * x)


def apical_terms(areas, scale, state, strength, area_ratio=1.05):
    """Return the apical energy and exact derivative with respect to each exterior area."""
    preferred = area_ratio * apical_activation(state)
    difference = areas / scale - preferred
    energy = .5 * strength * float(scale @ difference**2)
    return energy, strength * difference


def cortex_anchor_terms(sites, normals, offsets, radius, weights):
    """Finite one-sided normal attachment for generators of attached apical cells."""
    gaps = offsets[None, :] - sites @ normals.T
    facet = np.argmin(gaps, axis=1)
    depth = np.maximum(np.min(gaps, axis=1) / radius - .40, 0.)
    energy = .5 * float(weights @ depth**2)
    gradient = -(weights * depth / radius)[:, None] * normals[facet]
    return energy, gradient


def maturation_clock(amounts, volumes, reaction_scale):
    """Slow marker reactions near coexpression, symmetrically in the two markers."""
    n = len(volumes)
    n_scale, g_scale = UNIFORM_MARKERS[:, None] * volumes[None, :]
    bias = amounts[:n] / n_scale - amounts[n:2*n] / g_scale
    half_squared = MATURATION_IMBALANCE**2
    floor = 1. / reaction_scale
    span = 1. - floor
    denom = half_squared + bias**2
    multiplier = floor + span * bias**2 / denom
    derivative = 2. * span * half_squared * bias / denom**2
    return multiplier, derivative / n_scale, -derivative / g_scale


def screen_dry_hydraulics(net, graph, water_unit, start, end, probe):
    """Return crossings removed from trial dry steps, without spending trial water."""
    rejected = []
    for _ in range(len(net.opening) + 1):
        volumes, status = probe(net, start, end)
        if status != "completed":
            raise RuntimeError(f"Dry clearance trial failed: {status}")
        radii = graph.radius(volumes / water_unit)
        clearance = graph.clearance(radii)
        blocked = np.flatnonzero((volumes > 0.) & (clearance <= 0.))
        if not len(blocked):
            return rejected
        if np.any(~np.isfinite(net.opening[blocked])):
            raise RuntimeError("A blocked lens reopened during the dry clearance trial")
        net.opening[blocked] = np.inf
        rejected.extend(dict(pair=list(graph.pairs[i]), trial_water_pl=float(volumes[i] / 1000.),
                             trial_clearance=float(clearance[i])) for i in blocked)
    raise RuntimeError("Dry clearance trial exhausted the contact list")


class SurfaceCavity(pairs.LineageCavity):
    def __init__(self, *args, strength, use_slow_apical_state, area_ratio, local_growth, clear_seed, reaction_scale,
                 adaptive_reaction, junction_memory, anchor_strength, inner_cohesion, backload, progress, trace,
                 clearance_trial=False,
                 **kwargs):
        super().__init__(*args, **kwargs)
        self.strength, self.progress, self.trace = strength, progress, trace
        self.use_slow_apical_state = use_slow_apical_state
        self.area_ratio = area_ratio
        self.local_growth = local_growth
        self.clear_seed = clear_seed
        self.clearance_trial = clearance_trial
        self.opening_trial_interval = None
        self.opening_budget_um3 = None
        self.clearance_screen = []
        self.reaction_scale = reaction_scale
        self.adaptive_reaction = adaptive_reaction
        self.junction_memory = junction_memory
        self.anchor_strength = anchor_strength
        self.inner_cohesion = inner_cohesion
        self.backload = backload
        self.last_progress = 0.
        self.shape_rows = []
        self.relax_calls = self.relax_moved = 0
        self.relax_increments = []
        self.cortex_energy_drop = 0.
        self.crossings = []

    def pump_capacity(self):
        native = super().pump_capacity()
        if not self.backload:
            return native
        end = (16.625 - self.p.activate) * self.clock
        half = end / 2.
        ramp = self.p.pump_ramp_s
        if not native or ramp >= half:
            raise ValueError("The backloaded capacity requires the native finite cap and a short pump ramp")
        early = .7
        late = 1. + (1. - early) * (half - ramp / 2.) / (end - half)

        def capacity(seconds):
            if seconds < half:
                return early * native(seconds)
            if seconds < end:
                return late * native(seconds)
            return native(seconds)

        return capacity

    def hydraulics(self, t, normals, offsets, graph, fluid, stress, supply, load, rho, seal, dt):
        dry_and_active = not self.nb and not np.any(fluid[:, 0]) and t >= self.p.activate
        if self.clearance_trial and dry_and_active:
            start = (t - self.p.activate) * self.clock
            self.opening_trial_interval = start, start + dt * self.clock
        if self.clear_seed and dry_and_active:
            # Upper bound on total entry before the next geometry update.
            end_seconds = (t + dt - self.p.activate) * self.clock
            self.opening_budget_um3 = float(self.pump_capacity()(end_seconds) * dt * self.clock)
        try:
            out = super().hydraulics(t, normals, offsets, graph, fluid, stress, supply, load, rho, seal, dt)
        finally:
            self.opening_budget_um3 = None
            self.opening_trial_interval = None
        if out[4]:
            self.crossings.append(dict(t=round(float(t + dt), 8), count=int(out[4])))
        return out

    def lens_network(self, g, supply, rho, seal):
        net, kinds = super().lens_network(g, supply, rho, seal)
        if self.opening_trial_interval is not None:
            def probe(network, start, end):
                solver = pb.lens.LensHydraulics(network, self.pump_level, self.ambient_pa, self.p.lens_rtol,
                                                self.pump_capacity())
                return solver.advance(np.zeros(len(network.opening)), start, end, breaks=(0., self.p.pump_ramp_s))

            blocked = screen_dry_hydraulics(net, g, self.water, *self.opening_trial_interval, probe)
            if blocked:
                self.clearance_screen.append(dict(t=self.lens_age, blocked=blocked))
        if self.opening_budget_um3 is not None:
            volume = (self.opening_budget_um3 + float(net.seed.sum())) / self.water
            radii = g.radius(np.full(len(g.pairs), volume))
            blocked = g.clearance(radii) <= 0.
            net.opening[blocked] = np.inf
            self.clearance_screen.append(dict(t=self.lens_age, blocked=int(np.sum(blocked)), contacts=len(blocked),
                                               maximum_entry_pl=self.opening_budget_um3 / 1000.))
        return net, kinds

    def apical_relax(self, sites, geom, shares, normals, offsets, tensions, wall, n, step_dt, enclosed=True):
        if self.junction_memory is not None:
            tensions = self.junction_memory.effective(tensions)
        y, u, v = np.array([self.layer[a] for a in self.addr]).T
        if self.inner_cohesion:
            strength = apical_activation(v)
            tensions = tensions.copy()
            tensions[:n, :n] *= 1. - self.inner_cohesion * np.outer(strength, strength)
        state = u / np.maximum(u + v, 1e-12) if self.use_slow_apical_state else y
        scale = np.cbrt(36. * np.pi * geom["targets"][:n]**2)
        excess, coefficient = apical_terms(geom["walls"][:n], scale, state, self.strength, self.area_ratio)
        energy = pb.ref.interfacial_energy(geom, tensions, wall) + excess
        effective_wall = wall.copy()
        effective_wall[:n] += coefficient
        gradient = pb.ref.adjoint_site_gradient(sites, geom, normals, tensions, effective_wall)
        if self.anchor_strength:
            radius = np.sqrt(scale / (4. * np.pi))
            apical_face = np.clip(geom["walls"][:n] / (.2 * scale), 0., 1.)
            anchors = self.anchor_strength * scale * apical_face * apical_activation(state)
            attachment, direct_gradient = cortex_anchor_terms(sites[:n], normals, offsets, radius, anchors)
            energy += attachment
            gradient[:n] += direct_gradient
        self.relax_calls += 1
        if not np.all(np.isfinite(gradient)):
            raise ValueError("Non-finite gradient in apical area relaxation")
        if not np.any(gradient):
            self.relax_increments.append((step_dt, 0.))
            return sites, geom, 0
        rejected = 0
        for k in range(16):
            candidate = sites - step_dt * (.5**k) * gradient
            fit = pb.ref.constrain_compartments(candidate, shares, np.zeros(3), normals, offsets,
                                                geom["weights"], tol=1e-9)
            if fit is None:
                continue
            if enclosed and np.any(fit["walls"][n:] > 0.):
                rejected += 1
                continue
            extra, _ = apical_terms(fit["walls"][:n], scale, state, self.strength, self.area_ratio)
            new_energy = pb.ref.interfacial_energy(fit, tensions, wall) + extra
            if self.anchor_strength:
                attachment, _ = cortex_anchor_terms(candidate[:n], normals, offsets, radius, anchors)
                new_energy += attachment
            if new_energy <= energy + 1e-12:
                moved = np.any(candidate != sites)
                self.relax_moved += int(moved)
                self.relax_increments.append((step_dt, step_dt * .5**k if moved else 0.))
                self.cortex_energy_drop += max(0., energy - new_energy)
                return candidate, fit, rejected
        self.relax_increments.append((step_dt, 0.))
        return sites, geom, rejected

    def move(self, sites, vols, fit, affine, strain, graph, fluid, rho, pol, dt, dry_volume):
        if self.junction_memory is not None:
            self.junction_memory.update(self.addr, graph, pol, dt)
        if self.local_growth and self.nb:
            # Keep the measured envelope and current cavity volume. Reduce the
            # passive radial advection of core generators during a growth step.
            water = float(fluid[:, 0].sum() + self.body_water.sum())
            dilation = np.cbrt(dry_volume * (1. + lc.VUNIT_FRACTION * water) / fit["v_env"])
            radius_fraction = np.linalg.norm(np.linalg.solve(affine.T, sites.T).T, axis=1) / pb.R0
            weight = np.clip(radius_fraction, 0., 1.)**3
            sites = sites * ((1. + weight * (dilation - 1.)) / dilation)[:, None]
        if self.strength and self.nb:
            with patch.object(pb, "relax_enclosed", self.apical_relax):
                return super().move(sites, vols, fit, affine, strain, graph, fluid, rho, pol, dt, dry_volume)
        return super().move(sites, vols, fit, affine, strain, graph, fluid, rho, pol, dt, dry_volume)

    def signal(self, sites, fit, vols, graph, unit, fluids):
        inner = fit["walls"] <= INSIDE
        ii = np.flatnonzero(inner)
        adj = fit["areas"][np.ix_(ii, ii)] > 0.
        if len(ii):
            _, component = connected_components(csr_matrix(adj), directed=False)
            largest = int(np.bincount(component).max())
        else:
            largest = 0
        full = self.full_fit if self.nb else fit
        lining = full["areas"][:len(vols), len(vols):]
        total = float(lining.sum())
        scale = self.p.length_um_per_unit(self.dry) / pb.R0
        thickness = fit["volumes"][~inner] / fit["walls"][~inner] * scale
        cavity_depth = side_cosine = None
        if self.nb:
            cavity = full["vol_ctrs"][len(vols) + int(np.argmax(self.body_water))]
            cavity_norm = float(np.linalg.norm(cavity))
            cavity_depth = cavity_norm / float(full["r_env"])
            if cavity_norm > 0. and len(ii):
                inside_center = fit["vol_ctrs"][ii].mean(axis=0)
                norm = float(np.linalg.norm(inside_center)) * cavity_norm
                if norm > 0.:
                    side_cosine = float((inside_center @ cavity) / norm)
        self.shape_rows.append(dict(largest_inner=largest, inner_body_lining_fraction=(
            float(lining[inner].sum()) / total if total else None),
            body_count=self.nb, outer_thickness_p10_um=float(np.quantile(thickness, .1)),
            outer_thickness_median_um=float(np.median(thickness)), cavity_offset_over_radius=cavity_depth,
            inside_cavity_cosine=side_cosine, exterior_area_um2=(fit["walls"] * scale**2).tolist(),
            cavity_contact_area_um2=(lining.sum(axis=1) * scale**2).tolist()))
        return super().signal(sites, fit, vols, graph, unit, fluids)

    def row(self, i):
        s = self.snapshots[i]
        l = self.layer_trace[i]
        marker = np.asarray(s["state"])[:, :2]
        inside = np.asarray(s["inner"], bool)
        te = early.tl.classes(l["u"], l["v"])
        joint = {}
        for threshold in EXPRESSION_LEVELS:
            dp = np.all(marker >= threshold * UNIFORM_MARKERS, axis=1)
            joint[str(threshold)] = dict(inside=int(np.sum(dp & inside)), icm_class=int(np.sum(dp & (te == -1))))
        return dict(t=s["t"], n=s["n"], addresses=s["addresses"], inner="".join("1" if x else "0" for x in s["inner"]),
                    labels=s["labels"], te=te.tolist(), coexpression_proxy=joint,
                    water_pl=s["water"] * self.water_pl, share=s["share"], crossing=s["crossing"],
                    **self.shape_rows[i])

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.snapshots:
            self.trace.write(json.dumps(self.row(len(self.snapshots) - 1), allow_nan=False) + "\n")
            self.trace.flush()
        if self.reaction_scale == 1.:
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        native = pb.ref.integrate_grn_interval

        def integrate(net, *args, **kwargs):
            raw_rhs, raw_jac = net.rhs, net.jacobian
            cells = np.arange(net.n)

            def rhs(x):
                value = raw_rhs(x)
                if self.adaptive_reaction:
                    speed, _, _ = maturation_clock(x, net.volumes, self.reaction_scale)
                    value[:2 * net.n] *= np.tile(speed, 2)
                else:
                    value[:2 * net.n] /= self.reaction_scale
                return value

            def jacobian(x):
                value = raw_jac(x)
                if self.adaptive_reaction:
                    speed, d_n, d_g = maturation_clock(x, net.volumes, self.reaction_scale)
                    value[:2 * net.n] *= np.tile(speed, 2)[:, None]
                    rate_n, rate_g = raw_rhs(x)[:2 * net.n].reshape(2, net.n)
                    value[cells, cells] += rate_n * d_n
                    value[cells, cells + net.n] += rate_n * d_g
                    value[cells + net.n, cells] += rate_g * d_n
                    value[cells + net.n, cells + net.n] += rate_g * d_g
                else:
                    value[:2 * net.n] /= self.reaction_scale
                return value

            with patch.object(net, "rhs", rhs), patch.object(net, "jacobian", jacobian):
                return native(net, *args, **kwargs)

        with patch.object(pb.ref, "integrate_grn_interval", integrate):
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


def build(seed, arm, end, dt, reaction_scale, adaptive_reaction, recover_division, device, progress, trace):
    cfg = dict(early.SETTINGS, extra_division_rounds=1)
    params = early.rm.params(seed, dt=dt, end=end, gradient_device=device, **cfg)
    ch = early.CH
    junction_memory = None
    if arm == "area8junctions":
        from benchmarks.mouse_epithelial_contact_memory import EpithelialContactMemory

        junction_memory = EpithelialContactMemory(strength=.8, tau_form=.75, tau_decay=1.5)
    kw = dict(beta=ch["beta"], inherit=ch["inherit"], k=ch["k"], strength=CORTEX.get(arm, 0.),
              area_ratio=1.25 if arm == "area8wider" else 1.05,
              use_slow_apical_state=arm == "area8program", reaction_scale=reaction_scale,
              adaptive_reaction=adaptive_reaction,
              local_growth=arm == "area8localgrowth", clear_seed=arm == "area8clearseed",
              rate=1., junction_memory=junction_memory, anchor_strength=6. if arm == "area8anchor" else 0.,
              inner_cohesion=.65 if arm in ("area8cohesive", "area8cohesiveclear") else 0.,
              clearance_trial=arm == "area8cohesiveclear",
              backload=arm == "area8backload",
              progress=progress, trace=trace)
    if arm in ("area8size", "area8outerradial", "area8outerradialsize"):
        from benchmarks.mouse_asymmetric_daughter_size import AsymmetricDaughterSizeMixin
        from benchmarks.mouse_division_fit_recovery import DivisionFitRecoveryMixin
        from benchmarks.mouse_outer_radial_cleavage import OuterRadialCleavageMixin
        from benchmarks.mouse_tangential_cleavage import TangentialCleavageMixin

        class AsymmetricCavity(DivisionFitRecoveryMixin, AsymmetricDaughterSizeMixin,
                               OuterRadialCleavageMixin, TangentialCleavageMixin, SurfaceCavity):
            pass

        return AsymmetricCavity(params, asymmetric_daughter_size=arm != "area8outerradial", tangential_cleavage=True,
                                outer_radial_cleavage=arm != "area8size",
                                division_fit_recovery=recover_division, **kw)
    if arm in ("tangent", "area8tangent", "area16tangent", "area8wider", "area8localgrowth", "area8clearseed",
               "area8junctions", "area8anchor", "area8cohesive", "area8cohesiveclear", "area8backload"):
        from benchmarks.mouse_tangential_cleavage import TangentialCleavageMixin

        if recover_division:
            from benchmarks.mouse_division_fit_recovery import DivisionFitRecoveryMixin

            class RecoveredCavity(DivisionFitRecoveryMixin, TangentialCleavageMixin, SurfaceCavity):
                pass

            return RecoveredCavity(params, tangential_cleavage=True, division_fit_recovery=True, **kw)

        class TangentialCavity(TangentialCleavageMixin, SurfaceCavity):
            pass

        return TangentialCavity(params, tangential_cleavage=True, **kw)
    if recover_division:
        raise ValueError("The division refit audit is registered for the tangential candidates")
    return SurfaceCavity(params, **kw)


def reference_match(seed, rows, activate, dt):
    path = pairs.OUT / f"{seed}-{dt:g}-full.json"
    keys = ("addresses", "inner", "labels")
    if path.exists():
        raw = path.read_bytes()
        history = json.loads(raw)["history"]
    else:
        path = early.OUT / "runs" / f"early128-early-{seed}.json"
        if dt != DT or not path.exists():
            return None
        raw = path.read_bytes()
        archived = json.loads(raw)
        keys = ("addresses", "inner")
        history = []
        for state, layer in zip(archived["history"], archived["layer_steps"], strict=True):
            if state["t"] != layer["t"]:
                raise ValueError("Misaligned archived full-filling control")
            history.append(dict(layer, water_pl=state["water_pl"]))
    ref = {r["t"]: r for r in history}
    prefix = [r for r in rows if r["t"] <= activate]
    same_dry = len(prefix) == sum(t <= activate for t in ref) and all(
        r["t"] in ref and all(r[k] == ref[r["t"]][k] for k in keys) and
        abs(r["water_pl"] - ref[r["t"]]["water_pl"]) < 1e-8 for r in prefix)
    same_schedule = all(r["t"] in ref and r["addresses"] == ref[r["t"]]["addresses"] for r in rows)
    return dict(source=str(path), sha256=sha256(raw).hexdigest(), dry_match=same_dry, same_schedule=same_schedule,
                dry_marker_audit="labels" in keys)


def census(rows, n):
    r = next((x for x in rows if x["n"] == n), None)
    dry = next((x for x in rows if x["n"] == 32 and x["water_pl"] < 1e-8), None)
    if r is None or dry is None:
        return None
    roots = {a for a, m in zip(dry["addresses"], dry["inner"], strict=True) if m == "1"}
    marker = [label for label, bit in zip(r["labels"], r["inner"], strict=True) if bit == "1"]
    branch = [(a[:5], bit) for a, bit in zip(r["addresses"], r["inner"], strict=True) if a[:5] in roots]
    fully = [a for a in roots if all(bit == "1" for root, bit in branch if root == a)]
    keys = ("n", "t", "water_pl", "share", "body_count", "largest_inner", "outer_thickness_p10_um",
            "inner_body_lining_fraction", "cavity_offset_over_radius", "inside_cavity_cosine", "coexpression_proxy")
    return dict(**{k: r.get(k) for k in keys}, inside=len(marker), nanog=marker.count(1), gata6=marker.count(-1),
                unresolved=marker.count(0), roots=len(roots), covered_roots=len(fully),
                icm_class=r["te"].count(-1),
                original_inside=sum(bit == "1" for _, bit in branch), original_descendants=len(branch))


def verify_source_manifest(path):
    root = Path(__file__).resolve().parents[1]
    pins = json.loads(path.read_text())
    for relative, expected in pins.items():
        if sha256((root / relative).read_bytes()).hexdigest() != expected:
            raise RuntimeError(f"Pinned run source changed: {relative}")
    required = ("benchmarks/mouse_blastocyst_mechanics.py", "embryo/lens_hydraulics.py",
                "docs/mouse_blastocyst_paired_protocol.md")
    if not all(relative in pins for relative in required):
        raise ValueError("The paired manifest must include its runner, lens solver and protocol")
    return pins


def run(args):
    import torch

    torch.set_num_threads(1)
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    name = f"{args.seed}-{args.arm}-t{args.end:g}"
    if args.dt != DT:
        name += f"-dt{args.dt:g}"
    if args.reaction_scale != 1.:
        name += f"-rx{args.reaction_scale:g}"
    if args.adaptive_reaction:
        name += "-adaptive"
    if args.recover_division:
        name += "-recovery"
    path = out / f"{name}.json"
    progress = path.with_suffix(".progress.json")
    if path.exists():
        raise FileExistsError(path)
    stamp = time.monotonic()
    result = None
    pins = (verify_source_manifest(args.source_manifest) if args.source_manifest else
            {str(p): sha256(p.read_bytes()).hexdigest() for p in (Path(__file__), PROTOCOL)})
    data = dict(arm=args.arm, seed=args.seed, end=args.end, dt=args.dt, reaction_scale=args.reaction_scale,
                adaptive_reaction=args.adaptive_reaction,
                recover_division=args.recover_division,
                device=torch.cuda.get_device_name(args.device), rate=1., target=OBSERVATION,
                source_sha256=pins)
    with path.with_suffix(".history.jsonl").open("x") as trace:
        model = build(args.seed, args.arm, args.end, args.dt, args.reaction_scale, args.adaptive_reaction, args.recover_division,
                      args.device, progress, trace)
        records.write(progress, dict(t=0., n=1, water_pl=0., inner=0))
        print(f"{name} on {data['device']}", flush=True)
        try:
            result = model.run()
        except Exception:
            data["error"] = traceback.format_exc()
        rows = [model.row(i) for i in range(len(getattr(model, "snapshots", ())))]
        if rows:
            trace.write(json.dumps(rows[-1], allow_nan=False) + "\n")
    if args.source_manifest and pins != verify_source_manifest(args.source_manifest):
        raise RuntimeError("The run source manifest changed during execution")
    r64, r128 = census(rows, 64), census(rows, 128)
    clean = False
    if result is not None:
        ledger = result["lens_ledger_pl"]
        clean = (rows[-1]["t"] == args.end and not result["lens_status"]
                 and ledger["residual_abs"] <= 1e-5 * (ledger["influx"] - ledger["efflux"]) + 1e-9
                 and result["envelope_vol_error"] < 1e-9 and result["max_ligand_error"] < 1e-7)
        data.update(ledger=ledger, lens_status=result["lens_status"], envelope_vol_error=result["envelope_vol_error"],
                    max_ligand_error=result["max_ligand_error"], max_crossing=result["max_crossing"],
                    surface_area_max=result["body_surface_area_max"])
    saved_inside = data.get("surface_area_max") == 0. and not any(r["crossing"] for r in rows)
    sample_strict = saved_inside and data.get("max_crossing") == 0
    data.update(history=rows, t_reached=rows[-1]["t"] if rows else None, clean_solver=clean,
                saved_enclosure=saved_inside, sampled_strict_containment=sample_strict,
                hydraulics_crossings=model.crossings, clearance_screen=model.clearance_screen, r64=r64, r128=r128,
                lens_events=model.lens_events, body_log=model.body_log,
                reference=reference_match(args.seed, rows, model.p.activate, args.dt),
                relax_calls=model.relax_calls, relax_moved=model.relax_moved,
                cortex_energy_drop=model.cortex_energy_drop,
                tangential_divisions=getattr(model, "tangential_division_log", []),
                asymmetric_divisions=getattr(model, "asymmetric_daughter_size_log", []),
                outer_radial_divisions=getattr(model, "outer_radial_division_log", []),
                division_fit_recovery=getattr(model, "division_fit_recovery_log", []),
                runtime_s=time.monotonic() - stamp)
    records.write(path, data)
    records.write(progress, dict(t=data["t_reached"], n=rows[-1]["n"] if rows else None, done=True,
                                 clean_solver=clean, strict=sample_strict, r64=r64, r128=r128,
                                 error=data.get("error")))
    print(f"{name} completed, clean={clean}, strict={sample_strict}, inside64={None if r64 is None else r64['inside']}",
          flush=True)
    if "error" in data:
        raise RuntimeError(data["error"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--arm", choices=ARMS, required=True)
    p.add_argument("--end", choices=(17., 27.), type=float, default=17.)
    p.add_argument("--dt", choices=(DT, .0625), type=float, default=DT)
    p.add_argument("--reaction-scale", choices=(1., 4.), type=float, default=1.)
    p.add_argument("--adaptive-reaction", action="store_true")
    p.add_argument("--recover-division", action="store_true")
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--source-manifest", type=Path)
    p.add_argument("--device", default="cuda:0")
    args = p.parse_args()
    if args.adaptive_reaction and args.reaction_scale == 1.:
        p.error("Adaptive reaction timing needs a slowdown near coexpression")
    run(args)


if __name__ == "__main__":
    main()
