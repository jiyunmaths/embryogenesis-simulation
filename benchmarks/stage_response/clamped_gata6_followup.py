"""Run the registered finer gains with the same simulator and separate output files."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

from benchmarks.stage_response import clamped_gata6_self_activation as study

STUDY="2026-11-25-clamped-gata6-followup"
PIN=study.p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=study.p.ROOT/"archive/study-reviews"/STUDY
OUT=study.OUT.parent/"clamped-gata6-self-activation-followup-v1"
ARMS=[("intact",1.)]+[("direct",w) for w in (.999,.9975,.995,.9925)]+[("matched",w) for w in (.375,.25,.125,.05)]


def register():
    study.verify()
    manifest=study.OUT/"run.json"
    assert study.read(manifest)["registration"]==study.p.digest(study.PIN)
    files=[Path(__file__),study.PIN,manifest,study.p.ROOT/"docs/clamped_gata6_self_activation_followup_protocol.md"]
    study.p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),arms=ARMS,
                          hashes={str(f):study.p.digest(f) for f in files}))


def verify():
    study.verify()
    for f,digest in study.read(PIN)["hashes"].items():
        if study.p.digest(Path(f))!=digest:
            raise ValueError("Follow-up input changed: "+f)


def worker_output(folder):
    # Configure the destination for the original registered runner in child processes.
    study.OUT=folder


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=study.p.digest(PIN):
        raise ValueError("Output registration mismatch")
    token.write_text(study.p.digest(PIN)+"\n")
    jobs=[]
    for panel in study.PANELS:
        inputs=study.source(panel)
        jobs.extend((panel,kind,gain,*inputs) for kind,gain in ARMS)
    names={study.path_for(panel,k,w).name for panel,k,w,*_ in jobs}
    assert len(names)==len(jobs)
    with ProcessPoolExecutor(max_workers=5,initializer=worker_output,initargs=(OUT,)) as pool:
        list(pool.map(study.run_arm,jobs))
    study.p.write_json(OUT/"run.json",dict(registration=study.p.digest(PIN),
                       hashes={name:study.p.digest(OUT/name) for name in sorted(names)}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
