import copy
import importlib.util
from pathlib import Path

path = Path(__file__).with_name("independent_assessment.py")
spec = importlib.util.spec_from_file_location("unseen_independent_assessment", path)
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)


def fixture():
    rules = {"quadratic_rim_limits": {"6": .4, "9": .25, "12": .18}, "remaining_speed_max": .0001,
             "exact_clock_absolute": 1e-10, "reconstruction_relative": 1e-12}
    protocol = {"replacement_gates": rules}
    cases, extra, reported = [], {}, {}
    for cid in sorted(A.EXPECTED_CASES):
        n = int(cid.split("_")[0][1:])
        checks = {k: True for k in A.CASE_KEYS}
        checks["raw_facet_rim_force_rms_scaled"] = False
        checks["late_rms_speed_scaled"] = False
        cases.append({"spec": {"case_id": cid}, "checks": checks, "trajectory_complete": True,
                      "operational_error": None, "metrics": {"example": 0.1}})
        extra[cid] = {"complete": True, "quadratic_max": {6:.3, 9:.1, 12:.05}[n], "remaining_max": 1e-5,
                      "nonlocal_total": 0, "exact_interval_sum_error": 0., "reconstruction_energy_relative_max": 0.,
                      "reconstruction_volume_relative_max": 0.}
        reported[cid] = {"complete": True, "passed": True,
                         "replacement": dict.fromkeys(["quadratic_rim", "remaining_speed", "exact_embedding", "exact_clock", "reconstruction"], True)}
    pairs = [{"subdivisions": n, "checks": dict.fromkeys(A.PAIR_KEYS, True), "passed": True} for n in (6, 9, 12)]
    result = {"harness_summary": {"cases": cases, "paired_clock_checks": pairs, "mesh_checks": dict.fromkeys(A.MESH_KEYS, True)},
              "corrected": extra, "decision": {"per_case": reported, "qualified": True}}
    return protocol, result


def test_registered_success_and_nonqualification():
    p, r = fixture()
    assert A.decision(p, r)["reconstructed_qualified"]
    r["harness_summary"]["mesh_checks"]["medium_fine_energy"] = False
    r["decision"]["qualified"] = False
    out = A.decision(p, r)
    assert out["integrity_pass"] and not out["reconstructed_qualified"]


def test_missing_pair_cannot_pass_vacuously():
    p, r = fixture()
    r["harness_summary"]["paired_clock_checks"] = []
    out = A.decision(p, r)
    assert not out["integrity_pass"] and not out["reconstructed_qualified"]
    assert any("paired-clock identities" in x for x in out["issues"])


def test_incomplete_case_and_missing_gates_are_rejected():
    p, r = fixture()
    r["harness_summary"]["cases"][0]["trajectory_complete"] = False
    assert not A.decision(p, r)["integrity_pass"]
    p, r = fixture()
    del r["harness_summary"]["cases"][0]["checks"]["horizon"]
    assert not A.decision(p, r)["integrity_pass"]


def test_altered_reported_replacement_is_detected():
    p, r = fixture()
    cid = sorted(A.EXPECTED_CASES)[0]
    r["corrected"][cid]["remaining_max"] = .01
    assert not A.decision(p, r)["integrity_pass"]


def test_nonfinite_and_duplicate_paths_are_rejected():
    p, r = fixture()
    r["harness_summary"]["cases"][0]["metrics"]["example"] = float("nan")
    assert not A.decision(p, r)["integrity_pass"]
    p, r = fixture()
    r["harness_summary"]["cases"][1] = copy.deepcopy(r["harness_summary"]["cases"][0])
    assert not A.decision(p, r)["integrity_pass"]
