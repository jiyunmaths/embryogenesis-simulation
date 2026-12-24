"""Paths and frozen input for the e2 drainage assay."""
from pathlib import Path
import hashlib
import json
import os

HERE = Path(__file__).resolve().parent
TRACK = HERE.parent/"2026-12-02-e2-pocket-tracking"
PREVIOUS = HERE.parent/"2026-12-02-pocket-growth-hydraulics"
BASE = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks")
OUT = Path(os.environ.get("E2_DRAINAGE_OUTPUT", BASE/"blastocyst-e2-drainage-v1"))
RAW = Path(os.environ.get("E2_DRAINAGE_RAW", OUT/"raw"))
BURSTS = ["20201124_090513_05","20201124_093513_04"]
LOCK = "5e612665f4d16ae03a14aa326630bd1204be7db48ba0c6ae8e6e959b90318714"

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def write(path,record):
    path.parent.mkdir(exist_ok=True,parents=True)
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
    tmp.replace(path)

def lock():
    assert digest(HERE/"protocol.md")==LOCK
