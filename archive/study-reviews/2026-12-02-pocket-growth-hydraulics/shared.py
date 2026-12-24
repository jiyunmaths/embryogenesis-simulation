"""Shared provenance and output locations for the two retrospective tests."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "2026-12-02-e2-pocket-tracking"
BENCH = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks")
OUT = BENCH / "blastocyst-pocket-growth-hydraulics-v1"
LOCK = "38ff0571ff0ea67d4c55810b346ef3ee6ea453650abf1aa48da9493593097b04"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify_lock():
    if digest(HERE / "protocol.md") != LOCK:
        raise ValueError("Protocol changed")


def save(name, record):
    OUT.mkdir(parents=True, exist_ok=True)
    target = OUT / name
    part = target.with_suffix(".tmp")
    part.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    part.replace(target)
