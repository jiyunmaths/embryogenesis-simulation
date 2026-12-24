import json

import numpy as np
import pytest

from embryo.reporting import dumps_json, json_value, write_json


def test_nested_numpy_scalars_and_arrays_roundtrip(tmp_path):
    value = {"passed": np.bool_(True), "metrics": [np.float64(.25), np.int64(3)],
             "nested": (np.array([[True, False], [False, True]]),
                        np.array([np.uint64(2**64 - 1)]), np.array(4.5))}
    path = tmp_path / "report.json"
    write_json(path, value)
    actual = json.loads(path.read_text())
    assert actual == {"passed": True, "metrics": [.25, 3],
                      "nested": [[[True, False], [False, True]], [2**64 - 1], 4.5]}
    assert json.loads(dumps_json(value)) == actual


@pytest.mark.parametrize("bad", [float("nan"), np.float64("inf"), -float("inf"),
                                 np.array([1., np.nan]), np.array(float("inf"))])
def test_nonfinite_rejected_without_replacing_existing_report(tmp_path, bad):
    path = tmp_path / "report.json"
    path.write_text('{"valid": true}\n')
    with pytest.raises(ValueError):
        write_json(path, {"nested": [bad]})
    assert path.read_text() == '{"valid": true}\n'
    assert list(tmp_path.iterdir()) == [path]


@pytest.mark.parametrize("bad", [{1: "value"}, np.complex128(1 + 2j), {"bad": {1, 2}}])
def test_unsupported_types_rejected(bad):
    with pytest.raises(TypeError):
        json_value(bad)


def test_file_write_failure_preserves_original_and_cleans_temp(tmp_path, monkeypatch):
    path = tmp_path / "report.json"
    path.write_text("old")
    def fail_replace(src, dst):
        raise OSError("simulated rename failure")
    monkeypatch.setattr("embryo.reporting.os.replace", fail_replace)
    with pytest.raises(OSError):
        write_json(path, {"valid": np.bool_(True)})
    assert path.read_text() == "old"
    assert list(tmp_path.iterdir()) == [path]
