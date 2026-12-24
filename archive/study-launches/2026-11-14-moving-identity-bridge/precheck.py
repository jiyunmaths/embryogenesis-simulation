"""Source/manufactured/runtime-only preregistration freeze; no production paths."""
from __future__ import annotations
import hashlib,json,os,platform,shutil,subprocess,sys,time
from datetime import datetime,timezone
from pathlib import Path

REPO=Path(__file__).resolve().parents[3]
ARCHIVE=Path(__file__).resolve().parent
PROTOCOL=REPO/'docs/moving_identity_bridge_protocol.json'
RECEIPT=REPO/'docs/moving_identity_bridge_precheck.json'
PYTHON='/home/sji/miniforge3/envs/deeplearning/bin/python'


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def write(path,value):
    Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')


def run():
    started=time.perf_counter();os.chdir(REPO);sys.path.insert(0,str(REPO))
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[key]='1'
    from benchmarks.stage_response import moving_identity_bridge as study
    from benchmarks.stage_response import moving_identity_bridge_audit as independent
    from benchmarks.stage_response.identity_next_audit import Checks
    import numpy as np
    import scipy
    cfg=json.loads(PROTOCOL.read_text())
    review_path=ARCHIVE/'kernel_review.json';review=json.loads(review_path.read_text())
    if not (review.get('approved') is True or review.get('passed') is True):raise ValueError('Passing independent kernel review required')
    sources={Path(m.__file__).resolve().relative_to(REPO).as_posix() for m in list(sys.modules.values())
             if getattr(m,'__file__',None) and Path(m.__file__).resolve().is_relative_to(REPO) and str(m.__file__).endswith('.py')}
    sources.update(('docs/moving_identity_bridge_protocol.json','docs/moving_identity_bridge.md',
        'tests/test_moving_identity_bridge.py','tests/test_moving_identity_bridge_runner.py','tests/test_moving_identity_bridge_audit.py',
        'archive/study-launches/2026-11-14-moving-identity-bridge/precheck.py',
        'archive/study-launches/2026-11-14-moving-identity-bridge/moving_identity_runtime_preflight.py',
        'archive/study-launches/2026-11-14-moving-identity-bridge/kernel_review.json'))
    initial_sources={name:sha(REPO/name) for name in sorted(sources)}
    external={str(Path(cfg['parent']['root'])/name):pin for name,pin in {**cfg['parent']['hashes'],**cfg['parent']['source_hashes']}.items()}
    qualified=cfg['qualified_coupling'];old=Path(qualified['root'])
    external[str(old/'analysis/joint_assessment.json')]=qualified['joint_assessment_sha256']
    external.update({str(old/name):pin for name,pin in qualified['literal_reader_hashes'].items()})
    for name in ('embryo/contact_coupling.py','embryo/power_partition.py','embryo/spatial_ligand.py','embryo/tristable.py'):
        if sha(old/'source'/name)!=initial_sources[name]:raise ValueError('Held qualified physical source changed: '+name)
        external[str(old/'source'/name)]=initial_sources[name]
    runtime=cfg['runtime_dependency'];external[str(Path(runtime['directory'])/runtime['module'])]=runtime['sha256']
    def verify_inputs():
        for name,pin in initial_sources.items():
            if sha(REPO/name)!=pin:raise ValueError('Source changed during precheck: '+name)
        for path,pin in external.items():
            if sha(path)!=pin:raise ValueError('External input changed: '+path)
    verify_inputs()
    command=[PYTHON,'-m','pytest','-q','tests/test_moving_identity_bridge.py',
        'tests/test_moving_identity_bridge_runner.py','tests/test_moving_identity_bridge_audit.py']
    tests=subprocess.run(command,cwd=REPO,text=True,capture_output=True,timeout=120)
    test_log=ARCHIVE/'precheck_tests.log';test_log.write_text(tests.stdout+tests.stderr)
    if tests.returncode:raise RuntimeError('Manufactured bridge tests failed; see '+str(test_log))
    probe=subprocess.run([PYTHON,str(ARCHIVE/'moving_identity_runtime_preflight.py')],cwd=REPO,text=True,capture_output=True,timeout=90)
    (ARCHIVE/'runtime_preflight.log').write_text(probe.stdout+probe.stderr)
    if probe.returncode:raise RuntimeError('Real spawned runtime preflight failed')
    shutil.copyfile('/tmp/moving_identity_runtime_preflight.json',ARCHIVE/'moving_identity_runtime_preflight.json')
    runtime_result=json.loads((ARCHIVE/'moving_identity_runtime_preflight.json').read_text())
    if not runtime_result['passed']:raise RuntimeError('Runtime receipt does not pass')
    checks=Checks()
    for clock in cfg['source_clocks']:
        physical,budgets,metadata,pins=study.prepare_source(cfg,clock)
        independent.source_check(cfg,dict(metadata,initial_physical=physical,initial_budgets=budgets),dict(source_clock=clock,key=f'source{clock}'),checks)
    source_result=dict(passed=checks.passed,check_count=len(checks.rows),checks=checks.rows,scientific_integrations=0)
    write(ARCHIVE/'source_preflight.json',source_result)
    if not checks.passed:raise ValueError('Independent selected-source reconstruction failed')
    verify_inputs()
    for name in ('precheck_tests.log','runtime_preflight.log','moving_identity_runtime_preflight.json','source_preflight.json'):
        relative=(ARCHIVE/name).relative_to(REPO).as_posix();initial_sources[relative]=sha(ARCHIVE/name)
    receipt=dict(version='moving-contact-identity-source-precheck-v1',passed=True,utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=initial_sources['docs/moving_identity_bridge_protocol.json'],scientific_source_hashes=initial_sources,
        external_consumed_input_hashes=external,tests_command=command,tests_output=tests.stdout+tests.stderr,
        tests_sha256=sha(test_log),source_preflight_sha256=sha(ARCHIVE/'source_preflight.json'),
        runtime_preflight_sha256=sha(ARCHIVE/'moving_identity_runtime_preflight.json'),
        independent_kernel_review_sha256=sha(review_path),planned_paths=len(study.tasks(cfg)),
        planned_numerical_references=cfg['numerical_references'],scientific_source_file_count=len(initial_sources),
        external_input_count=len(external),workers=8,worker_address_space_gib=8,
        actual_spawned_worker_count=len(runtime_result['rows']),source_reconstruction_checks=len(checks.rows),
        new_scientific_paths=0,new_root_searches=0,elapsed_seconds=time.perf_counter()-started,
        environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),
        scope='Manufactured fixtures, exact accepted-source reconstruction and real spawned runtime initialization only. One engineered fixed-volume confined preparation; no new scientific trajectories or outcomes.')
    write(RECEIPT,receipt);print(json.dumps({k:receipt[k] for k in ('passed','scientific_source_file_count','external_input_count','planned_paths','actual_spawned_worker_count','elapsed_seconds')}))
    return receipt

if __name__=='__main__':run()
