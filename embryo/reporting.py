"""Strict, atomic JSON reporting for new simulation studies.

Existing study runners and their pinned hashes are intentionally not changed.
Arrays in JSON are for small reports only; save large trajectories separately.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
import tempfile

import numpy as np


def json_value(value):
    """Convert nested NumPy and built-in values to strict JSON values.

    Reject non-finite numbers and unsupported types rather than silently turning
    them into null, strings, or JavaScript's non-standard NaN/Infinity tokens.
    Keys must be strings, avoiding collisions after implicit key coercion.
    """
    if value is None or isinstance(value, (str, bool)):
        return value
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        result = float(value)
        if not math.isfinite(result):
            raise ValueError("non-finite or out-of-range JSON number")
        return result
    if isinstance(value, np.ndarray):
        return json_value(value.tolist())
    if isinstance(value, (list, tuple)):
        return [json_value(item) for item in value]
    if isinstance(value, dict):
        if not all(isinstance(key, str) for key in value):
            raise TypeError("JSON report keys must be strings")
        return {key: json_value(item) for key, item in value.items()}
    raise TypeError(f"unsupported JSON report type: {type(value).__name__}")


def dumps_json(value, *, indent=2, sort_keys=False):
    """Serialize a strict report; raise before any output on invalid values."""
    return json.dumps(json_value(value), indent=indent, sort_keys=sort_keys,
                      allow_nan=False)


def write_json(path, value, *, indent=2, sort_keys=False):
    """Atomically replace a report after fully validating and encoding it."""
    payload = dumps_json(value, indent=indent, sort_keys=sort_keys) + "\n"
    path = Path(path)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp",
                                     dir=path.parent, text=True)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            stream.write(payload)
        os.replace(temporary, path)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise
