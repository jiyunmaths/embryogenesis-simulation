"""Read-only saved audit checks; synthetic arrays, without mechanics runs."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


MODULE = Path(__file__).resolve().parents[1]/"archive/study-runs/2026-11-07-interface-calibration/assess.py"
module_spec = importlib.util.spec_from_file_location("interface_saved_audit", MODULE)
audit = importlib.util.module_from_spec(module_spec)
module_spec.loader.exec_module(audit)


def write(path, value):
    path.write_text(json.dumps(value, allow_nan=False))


def rehash(directory):
    result = json.loads((directory/"result.json").read_text())
    result["saved_sha256"] = {name:audit.digest(directory/name) for name in audit.SAVED_FILES}
    write(directory/"result.json", result)


def metadata(spec, time):
    width = spec["interface_width"]
    m = .085/width
    return dict(spec=spec, config=dict(grid=spec["grid"], extent=spec["extent"],
        dt=m*spec["dt"], interface_width=width, surface_tension=m),
        setup=dict(mobility=m, physical_dt=spec["dt"], mechanical_dt=m*spec["dt"],
                   reference_width=.085, planar_sigma=.085*np.sqrt(2)/6,
                   surface_tension=m, interface_width=width),
        time=time, physical_dt=spec["dt"], mobility=m)


def make_study(root, widths=(.085,), panel="main"):
    """Symmetric 2x2x2 core, with its occupancy calculated independently."""
    jobs = []
    for width in widths:
        for clock, dt in (("coarse", .001875), ("fine", .0009375)):
            key = f"width{width}_{clock}"
            grid, extent, peak = 6, .3, .75+2e-8
            dx = 2*extent/grid
            volume = peak**2*(3-2*peak)*8*dx**3
            radius = float(np.cbrt(3*volume/(4*np.pi)))
            spec = dict(kind="single", preparation="isolated", radius=radius,
                grid=grid, extent=extent, interface_width=width,
                surface_tension=.085/width, mobility=.085/width,
                dt=dt, end=1.5, interval=.075, panel=panel)
            job = dict(key=key, radius=radius, width=width, grid=grid,
                extent=extent, dt=dt, panel=panel, kind="single",
                preparation="isolated", clock=clock, spec=spec)
            jobs.append(job)
            d = root/"cases"/key
            d.mkdir(parents=True)
            visible = np.zeros((1, grid, grid, grid), np.float32)
            carry = np.zeros_like(visible, dtype=float)
            visible[:, 2:4, 2:4, 2:4] = .75
            carry[:, 2:4, 2:4, 2:4] = 2e-8
            for filename, time in (("initial.npz", 0.), ("endpoint.npz", 1.5)):
                np.savez(d/filename, phi=visible, phase_carry=carry, target=[volume],
                         metadata=np.array(json.dumps(metadata(spec, time))))
            raw_force = dict(max_abs=.02, rms=.001, interface_rms=.002,
                             discrete_directional_dissipation=.003, interface_voxels=8)
            physical_force = {k:v*(.085/width) if k != "interface_voxels" else v
                              for k,v in raw_force.items() if k != "discrete_directional_dissipation"}
            physical_force["squared_rhs_integral"] = .003*(.085/width)**2
            physical_force["energy_decay_rate"] = .003*(.085/width)
            row = dict(volumes=[volume], target=[volume], centers=[[0.,0.,0.]],
                peak_phi=[peak], boundary_occupancy=0., max_volume_error=0.,
                min_radius_voxels=radius/dx, components=[1], core_voxels=[8],
                clipped_fraction=0., energy=dict(total=.1),
                force_effective=raw_force, force_visible=raw_force,
                physical_rhs_effective=physical_force, physical_rhs_visible=physical_force,
                force_dynamic_max=.02*.085/width,
                physical_dt=dt, mechanical_dt=dt*.085/width,mobility=.085/width,
                continuum_sigma=.085*np.sqrt(2)/6,
                discrete_planar_sigma=audit.planar_diagnostic(spec)["discrete_planar_sigma"],
                interface_voxels=width/dx,
                epsilon_over_radius=[width/radius],
                axial_contour_geometry=dict(resolved=True, gap=None))
            history = [dict(row, time=float(t)) for t in np.arange(21)*.075]
            initial_checks = dict(volume=True, connected_core=True, finite_volumes=True)
            write(d/"setup.json", dict(spec=spec, setup=metadata(spec,0.)["setup"], initial_checks=initial_checks))
            write(d/"history.json", history)
            write(d/"result.json", dict(complete=True, passed=True,
                checks=dict(initial=True, finite=True, volume=True, boundary=True,
                            radius=True, clipping=True, connectivity=True),
                initial_checks=initial_checks, endpoint=history[-1],
                stationarity=dict(candidate_equilibrium=False), saved_sha256={}))
            rehash(d)
    pin = root/"pin.txt"
    pin.write_text("immutable input")
    write(root/"protocol.json", dict(config=dict(end=1.5,interval=.075,
        limits=dict(volume=.05,boundary=1e-8,clipping=0.,radius=0.,
                    initial_volume=1e-9,field=.01,relative_volume=.005,
                    relative_center=.01,late_window=.3,late_relative=.01,force_candidate=1e-4),
        domain_references={}), jobs=jobs, pinned_sha256={str(pin):audit.digest(pin)}))
    return jobs


def test_complete_panel_keeps_nonequilibrium_as_outcome(tmp_path):
    make_study(tmp_path)
    result = audit.review(tmp_path)
    assert result["complete"] and result["passed"], result["errors"]
    assert result["completed_paths"] == 2
    assert len(result["clock_pairs"]) == 1
    assert result["candidate_equilibria"] == []
    json.dumps(result, allow_nan=False)


def test_clock_pairs_never_mix_interface_widths(tmp_path):
    make_study(tmp_path, widths=(.085,.0425))
    result = audit.review(tmp_path)
    assert result["passed"], result["errors"]
    assert len(result["clock_pairs"]) == 2
    assert {r["interface_width"] for r in result["clock_pairs"]} == {.085,.0425}
    for row in result["clock_pairs"]:
        assert len(row["members"]) == 2


def test_missing_clock_not_replaced_by_another_width(tmp_path):
    jobs = make_study(tmp_path, widths=(.085,.0425))
    protocol = json.loads((tmp_path/"protocol.json").read_text())
    protocol["jobs"] = [jobs[0],jobs[-1]]
    write(tmp_path/"protocol.json",protocol)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert all(not pair["passed"] for pair in result["clock_pairs"])


def test_physical_and_native_clocks_and_constants_are_both_checked():
    spec = dict(kind="single",preparation="isolated",radius=.2,
        grid=120,extent=1.12,interface_width=.0425,dt=.001875)
    m = metadata(spec,1.5)
    assert audit.verify_metadata(m,spec,1.5)["passed"]
    m["config"]["dt"] = spec["dt"]
    assert not audit.verify_metadata(m,spec,1.5)["passed"]
    m = metadata(spec,1.5)
    m["mobility"] = 1.
    assert not audit.verify_metadata(m,spec,1.5)["passed"]
    m = metadata(spec,1.5)
    m["config"]["surface_tension"] = 1.
    assert not audit.verify_metadata(m,spec,1.5)["passed"]


def test_effective_carry_tamper_not_hidden_by_new_hash(tmp_path):
    jobs = make_study(tmp_path)
    d = tmp_path/"cases"/jobs[0]["key"]
    with np.load(d/"endpoint.npz",allow_pickle=False) as saved:
        payload = {k:saved[k].copy() for k in saved.files}
    payload["phase_carry"][:,2:4,2:4,2:4] += .001
    np.savez(d/"endpoint.npz",**payload)
    rehash(d)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("peak_phi disagrees" in e for e in result["errors"])
    assert any("volumes disagrees" in e for e in result["errors"])


def test_metadata_tamper_not_hidden_by_new_hash(tmp_path):
    jobs = make_study(tmp_path)
    d = tmp_path/"cases"/jobs[0]["key"]
    with np.load(d/"initial.npz",allow_pickle=False) as saved:
        payload = {k:saved[k].copy() for k in saved.files}
    meta = json.loads(str(payload["metadata"]))
    meta["physical_dt"] *= 2
    payload["metadata"] = np.array(json.dumps(meta))
    np.savez(d/"initial.npz",**payload)
    rehash(d)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("physical dt metadata" in e for e in result["errors"])


def test_input_and_saved_file_hash_tamper_fail(tmp_path):
    jobs = make_study(tmp_path)
    (tmp_path/"pin.txt").write_text("changed")
    d = tmp_path/"cases"/jobs[0]["key"]
    (d/"history.json").write_text((d/"history.json").read_text()+" ")
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("registered pins: hash mismatch" in e for e in result["errors"])
    assert any("hash mismatch: history.json" in e for e in result["errors"])


def test_unscaled_physical_force_cannot_pass(tmp_path):
    jobs = make_study(tmp_path, widths=(.0425,))
    d = tmp_path/"cases"/jobs[0]["key"]
    history = json.loads((d/"history.json").read_text())
    history[-1]["physical_rhs_effective"]["max_abs"] /= 2
    write(d/"history.json",history)
    rehash(d)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("not mobility-scaled" in e for e in result["errors"])


def test_incomplete_and_off_clock_records_never_pass(tmp_path):
    jobs = make_study(tmp_path)
    d = tmp_path/"cases"/jobs[0]["key"]
    history = json.loads((d/"history.json").read_text())
    history[1]["time"] += .001
    write(d/"history.json",history)
    rehash(d)
    (tmp_path/"cases"/jobs[1]["key"]/"result.json").unlink()
    result = audit.review(tmp_path)
    assert not result["complete"] and not result["passed"]
    assert result["pending"] == [jobs[1]["key"]]
    assert any("physical observation clock" in e for e in result["errors"])


def domain_arrays():
    small_spec = dict(grid=4,extent=.4,radius=.2)
    wide_spec = dict(grid=8,extent=.8,radius=.2)
    wide_field = np.zeros((1,8,8,8))
    wide_field[:,3:5,3:5,3:5] = .75
    small_field = wide_field[:,2:6,2:6,2:6].copy()
    volume = float((wide_field**2*(3-2*wide_field)).sum()*.2**3)
    def rec(field):
        return dict(field=field,target=np.array([volume]),volumes=np.array([volume]),
                    centers=np.zeros((1,3)),peak_phi=np.array([.75]))
    return rec(small_field),rec(wide_field),small_spec,wide_spec


def test_domain_comparison_is_exact_aligned_crop_with_full_volumes():
    small,wide,ss,ws = domain_arrays()
    result = audit.compare_domains(small,wide,ss,ws,{})
    assert result["passed"]
    assert result["crop"] == [2,6]
    assert result["endpoint_field_max"] == 0.
    assert result["coordinate_error_max"] < 1e-12
    assert result["reference_outside_crop_fraction"] == [0.]
    # Full physical stock is compared even when the pointwise crop matches.
    wide["volumes"] *= 1.01
    result = audit.compare_domains(small,wide,ss,ws,{})
    assert not result["passed"]
    assert not result["checks"]["endpoint_volume"]
    assert result["reference_outside_crop_fraction"][0] > 0


def test_domain_crop_rejects_coordinate_misalignment():
    small,wide,ss,ws = domain_arrays()
    ws["extent"] = .81
    with pytest.raises(ValueError,match="central-half"):
        audit.compare_domains(small,wide,ss,ws,{})


def test_domain_crop_retains_carry_and_peak_gates():
    small,wide,ss,ws = domain_arrays()
    small["field"][0,1,1,1] += .02
    small["peak_phi"][0] += .02
    result = audit.compare_domains(small,wide,ss,ws,{})
    assert not result["passed"]
    assert not result["checks"]["endpoint_field"]
    assert not result["checks"]["peak_phi"]


def test_stationarity_uses_physical_rhs_not_unscaled_force(tmp_path):
    jobs = make_study(tmp_path,widths=(.0425,))
    d = tmp_path/"cases"/jobs[0]["key"]
    history = json.loads((d/"history.json").read_text())
    for row in history:
        for key in ("physical_rhs_effective","physical_rhs_visible"):
            row[key]["max_abs"] = .00015
        for key in ("force_effective","force_visible"):
            row[key]["max_abs"] = .000075
    result = audit._stationarity(history,dict(late_window=.3,late_relative=.01,force_candidate=.0001))
    assert not result["candidate_equilibrium"]
    assert result["maximum_physical_force"] == .00015


def add_domain_references(root, jobs):
    protocol = json.loads((root/"protocol.json").read_text())
    for job in jobs:
        source = root/"cases"/job["key"]
        destination = root/"older"/job["clock"]
        destination.mkdir(parents=True)
        wide_spec = dict(job["spec"], grid=12, extent=.6)
        for filename, time in (("initial.npz",0.),("endpoint.npz",1.5)):
            with np.load(source/filename,allow_pickle=False) as saved:
                visible = np.zeros((1,12,12,12),np.float32)
                carry = np.zeros_like(visible,dtype=float)
                visible[:,3:9,3:9,3:9] = saved["phi"]
                carry[:,3:9,3:9,3:9] = saved["phase_carry"]
                np.savez(destination/filename,phi=visible,phase_carry=carry,
                    target=saved["target"],metadata=np.array(json.dumps(metadata(wide_spec,time))))
        (destination/"history.json").write_bytes((source/"history.json").read_bytes())
        write(destination/"result.json",dict(complete=True,passed=True))
        protocol["config"]["domain_references"]["g6_"+job["clock"]] = dict(
            directory=str(destination),grid=12,extent=.6,small_grid=6,clock=job["clock"])
        for filename in ("initial.npz","endpoint.npz","history.json","result.json"):
            path = destination/filename
            protocol["pinned_sha256"][str(path)] = audit.digest(path)
    write(root/"protocol.json",protocol)


def test_full_domain_reference_audit_requires_pins_and_matching_clock(tmp_path):
    jobs = make_study(tmp_path,panel="domain")
    add_domain_references(tmp_path,jobs)
    result = audit.review(tmp_path)
    assert result["passed"],result["errors"]
    assert len(result["domain_pairs"]) == 2
    assert all(pair["passed"] for pair in result["domain_pairs"])
    protocol = json.loads((tmp_path/"protocol.json").read_text())
    protocol["config"]["domain_references"]["g6_coarse"]["clock"] = "fine"
    write(tmp_path/"protocol.json",protocol)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("does not match radius, width, clock" in e for e in result["errors"])


def test_pinned_domain_reference_tampering_is_detected(tmp_path):
    jobs = make_study(tmp_path,panel="domain")
    add_domain_references(tmp_path,jobs)
    path = tmp_path/"older/coarse/endpoint.npz"
    with np.load(path,allow_pickle=False) as saved:
        data = {k:saved[k].copy() for k in saved.files}
    data["phase_carry"][:,5:7,5:7,5:7] += .02
    np.savez(path,**data)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("registered pins: hash mismatch" in e for e in result["errors"])
    assert any(not pair["passed"] for pair in result["domain_pairs"])


def test_unpinned_domain_reference_cannot_be_silently_used(tmp_path):
    jobs = make_study(tmp_path,panel="domain")
    add_domain_references(tmp_path,jobs)
    protocol = json.loads((tmp_path/"protocol.json").read_text())
    protocol["pinned_sha256"].pop(str(tmp_path/"older/coarse/initial.npz"))
    write(tmp_path/"protocol.json",protocol)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("Domain reference initial.npz is not pinned" in e for e in result["errors"])
