"""Read-only saved-result checks and a concise engineering assessment."""
import hashlib
import json
from pathlib import Path
import statistics

REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/2026-11-06-development-speed')

def read(path):return json.loads(Path(path).read_text())
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,value):Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')

def assess():
    p=read(ROOT/'protocol.json');report=read(ROOT/'report.json');env=read(ROOT/'environment.json')
    assert report['passed'] and not report['production_automatically_changed'] and not report['full_development_qualified']
    assert read(ROOT/'status.json')['state']=='complete'
    for path,digest in p['source_sha256'].items():assert sha(path)==digest,path
    assert len(report['timings'])==len(p['cases'])==8
    table=[];error_rows=[]
    for case in p['cases']:
        folder=ROOT/'timings'/case['key'];r=read(folder/'result.json');raw=read(folder/'progress.json')
        assert r['case']==case and r['passed']
        assert r['timings']==raw['timings']
        assert {(x['trial'],x['variant']) for x in raw['timings']}=={
            (i,v) for i in range(p['rounds']) for v in p['variants']}
        med={v:statistics.median(x['ms_per_step'] for x in raw['timings'] if x['variant']==v) for v in p['variants']}
        assert med==r['median_ms']
        for v in p['variants'][1:]:
            ratios=[next(x['seconds'] for x in raw['timings'] if x['variant']=='baseline' and x['trial']==i)/
                    next(x['seconds'] for x in raw['timings'] if x['variant']==v and x['trial']==i) for i in range(p['rounds'])]
            assert ratios==r['paired_speedups'][v]
            assert statistics.median(ratios)==r['median_speedup'][v]
        maximum={k:max(e[k] for e in raw['errors']) for k in p['limits']}
        assert maximum==r['maximum_errors']
        assert all(0<=maximum[k]<=limit for k,limit in p['limits'].items())
        table.append(dict(case=case['key'],starting_cells=case['cells'],active=case['active'],
            baseline_ms=med['baseline'],combined_ms=med['combined'],speedup=r['median_speedup']['combined'],
            percent_time_saved=100*(1-1/r['median_speedup']['combined']),
            individual_speedups=r['median_speedup']))
        error_rows.append(maximum)
    assert {x['case']['key'] for x in report['extended']}==set(p['extended_cases'])
    for r in report['extended']:
        assert r['passed'] and r['births']>=1 and r['exact_restart_steps']==p['exact_restart_steps']
        assert r['steps']==round(p['extended_window']/r['case']['dt'])
        maximum={k:max(e[k] for e in r['errors']) for k in p['limits']}
        assert maximum==r['maximum_errors']
        assert all(0<=maximum[k]<=limit for k,limit in p['limits'].items())
        error_rows.append(maximum)
    off=read(ROOT/'feedback-off/report.json')
    assert off['passed'] and len(off['results'])==2
    for r in off['results']:
        assert r['passed'] and r['initial']['cells'] in (32,64)
        assert all(0<=r['errors'][k]<=limit for k,limit in p['limits'].items())
        error_rows.append(r['errors'])
    maximum={k:max(e[k] for e in error_rows) for k in p['limits']}
    result=dict(engineering_screen_passed=True,scope=p['scope'],source_histories=[1202],
        numerical_methods_changed=['adhesion summation order','pressure projection reduction order and batching'],
        equations_timestep_and_precision_changed=False,table=table,maximum_errors=maximum,
        feedback_off_controls=off,
        extended=[dict(case=r['case']['key'],steps=r['steps'],births=r['births'],
            physical_duration=r['physical_duration'],exact_restart_steps=r['exact_restart_steps']) for r in report['extended']],
        report_sha256=sha(ROOT/'report.json'),protocol_sha256=sha(ROOT/'protocol.json'),
        audit_sha256=sha(__file__),device=env['device'],seconds=report['seconds'],
        production_backend_automatically_changed=False,full_development_qualified=False,
        scientific_study_resumed=False)
    write(ROOT/'assessment.json',result)
    write(REPO/'docs/development_speed_assessment.json',dict(root=str(ROOT),**result))
    rows=['| Starting state | Clock | Baseline ms/step | Combined ms/step | Speedup |',
          '| --- | --- | ---: | ---: | ---: |']
    for r in table:
        clock,state=r['case'].split('_',1)
        rows.append(f"| {state}, {r['starting_cells']} cells | {clock} | {r['baseline_ms']:.2f} | {r['combined_ms']:.2f} | {r['speedup']:.3f}x |")
    lo=min(r['speedup'] for r in table);hi=max(r['speedup'] for r in table)
    text=f'''# Developmental GPU acceleration: assessment

Both isolated methods pass the registered engineering screen on the GTX1080Ti.
The combined candidate achieves **{lo:.3f}–{hi:.3f}x checked-step speedup** across
eight starting contexts at two clocks. These are existing states from one
history, not eight independent embryos. Three timing rounds alternate arm
order after the first baseline. Restore, output, spatial comparison and
checkpoint replay are excluded from step timings; no complete-study speedup
was measured. Speedup is the median of three paired ratios; the millisecond
columns show separate medians, so their ratio can differ slightly.

{chr(10).join(rows)}

The active entries can complete a birth during warmup, so cell counts in the
table describe the saved starting checkpoints. The original timestep,
float64 phase carry and regulatory/chemical corrections, equations,
conservative transport, division rules and every-step failure checks remain.

## Numerical agreement

Maximum sampled chemical log discrepancy: **{maximum['chemical_log']:.3g}**.
Maximum legacy chemical log discrepancy: **{maximum['legacy_log']:.3g}**.
Relative volume and transport discrepancies: **{maximum['relative_volume']:.3g}**
and **{maximum['relative_transport']:.3g}**. Absolute polarity discrepancy:
**{maximum['polarity']:.3g}**. Maximum visible/effective phase differences:
**{maximum['visible_phase']:.3g} / {maximum['effective_phase']:.3g}**.

The extended comparisons span t=18–18.12 (512 fine/1024 refined steps),
including actual births. Discrete IDs, birth order, active-parent sets and
birth times match. Each distinct candidate checkpoint restores exactly and
reproduces eight additional checked steps, including carry, regulatory
amounts/corrections, source/loss budgets, random states and native geometry
epochs. Initial component/isolation tests: **24 passed on the actual GPU**.

Two additional 64-step feedback-OFF controls pass at32 and64 cells. One uses
the interrupted history1203's preserved t=20.7 checkpoint; the other uses
history1202 after the complete division wave. These are numerical context
checks, not new scientific histories or repeated timing trials. Their single
paired timings are excluded from the speedup range above.

This is short-path numerical agreement against the retained qualified
implementation, not bitwise equivalence between implementations. Exact replay
means that the candidate reproduces its own continuation. The saved-result
audit independently recomputes timing ratios and error maxima and verifies
pinned source hashes; the execution-level GPU comparisons and replay are not
rerun by that read-only audit.

## Scope and use

The candidates are opt-in implementations in
`archive/benchmarks/2026-11-06-development-speed/`. They support the tested
whole-generation material-feedback setting, including nonconstant adhesion
and active cytokinesis. The component tests additionally cover zero adhesion
contrast. Polarity-tension contrast is zero in the moving comparisons. No
whole-development or independent-history qualification is inferred.

Use the combined candidate for the next explicitly declared acceptance window;
retain the baseline reference. Original production modules and old checkpoints
are unchanged, and no scientific job was resumed. The stopped history1203
study retains its t=20.7 periodic checkpoint; preserve its pinned backend and
record any future method transition explicitly.

These changes reduce calculation time moderately. Larger gains will require
reducing spatial work (local cell grids) or the number of accurate timesteps
(a different integrator), with conservation and trajectory checks. Do not
discard phase carry or loosen failure gates to increase throughput.

Data: `{ROOT}`. See [registered design](development_speed_benchmark.md) and
[machine-readable assessment](development_speed_assessment.json).
'''
    (REPO/'docs/development_speed_assessment.md').write_text(text)
    print(json.dumps(result,indent=2))

if __name__=='__main__':assess()
