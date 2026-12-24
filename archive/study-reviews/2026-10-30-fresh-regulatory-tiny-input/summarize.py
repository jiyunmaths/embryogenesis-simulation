"""Read-only verification of completed audits and observation-level effects."""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import wasserstein_distance

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-tiny-input')
RECOVERY=ROOT/'memory-recovery-20261030'
read=lambda f:json.loads(Path(f).read_text())


def sha(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def summarize():
    status=read(ROOT/'status.json');audit=read(ROOT/'review.json');recovery=read(RECOVERY/'review.json')
    p=read(ROOT/'protocol.json');rp=read(RECOVERY/'protocol.json');collected=read(ROOT/'collected.json')
    assert status['state']=='complete_reviewed' and status['passed'] and not status['failures']
    assert audit['numerical_passed'] and audit['review_integrity_passed'] and recovery['passed']
    checked={}
    def verify(f,expected):
        actual=sha(f);assert actual==expected,str(f);checked[str(f)]=actual
    verify(ROOT/'review.json',status['review_sha256'])
    verify(RECOVERY/'review.json',status['recovery_review_sha256'])
    verify(ROOT/'review.json',recovery['original_review_sha256'])
    verify(ROOT/'protocol.json',audit['protocol_sha256'])
    verify(ROOT/'protocol.json',rp['scientific_protocol_sha256'])
    verify(ROOT/'protocol.json',collected['protocol_sha256'])
    verify(RECOVERY/'protocol.json',status['recovery_protocol_sha256'])
    verify(ROOT/'collected.json',audit['pinned_sha256'][str(ROOT/'collected.json')])
    original=REPO/'archive/study-runs/2026-10-30-fresh-regulatory-tiny-input'
    verify(original/'review.py',audit['script_sha256'])
    verify(original/'review.json',status['review_sha256'])
    verify(REPO/'docs/fresh_regulatory_tiny_input_assessment.json',status['review_sha256'])
    # Current execution sources and small provenance records. The completed
    # independent audits already checked their full 267/277-file manifests;
    # avoid rereading unrelated multi-GB historical inputs here.
    for f,digest in rp['pinned_sha256'].items():
        if Path(f).stat().st_size < 1024**2:verify(f,digest)
    records={r['job']['key']:r for r in collected['records']}
    assert len(records)==16 and len(audit['comparisons'])==24
    tables={}
    for key,row in records.items():
        folder=Path(row['folder']);result=read(folder/'result.json')
        verify(folder/'result.json',audit['pinned_sha256'][str(folder/'result.json')])
        assert result['complete'] and result['passed']
        for name,digest in result['files'].items():verify(folder/name,digest)
        assert not (folder/'failure.json').exists()
        table={}
        for sample in read(folder/'samples.json'):
            k=(sample['time'],tuple(sample['ids']))
            y=np.array(sample['concentrations'])
            if k in table:np.testing.assert_array_equal(y,table[k])
            table[k]=y
        tables[key]=table
    stats={r['job']['key']:r for r in audit['reference_checks']}
    first=stats['fine_zero_Radau_tighter']
    final_equal=all(r['final_addresses']==first['final_addresses'] and
                    r['final_profiles']==first['final_profiles'] for r in stats.values())
    assert final_equal
    effects={};rows=[]
    for clock in ('fine','refined'):
        history=read(Path(p['source'])/f'h1201_control_{clock}'/'history.json')
        effects[clock]=[]
        for effect in audit['effects'][clock]:
            suffix=f"{effect['method']}_{effect['level']}"
            zero=tables[f'{clock}_zero_{suffix}'];tiny=tables[f'{clock}_tiny_{suffix}']
            series=[]
            for h,expected in zip(history,effect['series']):
                k=(h['time'],tuple(h['ids']));a,b=zero[k],tiny[k]
                sd=float(np.std(np.log(b[0]))-np.std(np.log(a[0])))
                distribution=[float(wasserstein_distance(np.log(a[i]),np.log(b[i]))) for i in range(3)]
                matched=float(abs(np.log(b/a)).max())
                assert sd==expected['sd_difference'] and distribution==expected['distribution']
                assert matched==expected['homologous_log'] and h['time']==expected['time']
                series.append(dict(time=h['time'],sd_difference=sd,distribution=distribution,homologous_log=matched))
            assert len(series)==161
            effects[clock].append(series)
            rows.append(dict(clock=clock,method=effect['method'],level=effect['level'],
                final_zero_sd=stats[f'{clock}_zero_{suffix}']['final_sd'],
                final_tiny_sd=stats[f'{clock}_tiny_{suffix}']['final_sd'],
                final_sd_difference=series[-1]['sd_difference'],
                peak_sd_difference=max(abs(x['sd_difference']) for x in series),
                peak_distribution=max(max(x['distribution']) for x in series),
                final_distribution=series[-1]['distribution'],
                assignment_changes={k:len(v) for k,v in effect['assignment_changes'].items()}))
    resolutions={}
    for metric in ('sd_difference','distribution'):
        arrays=[]
        for clock in ('fine','refined'):
            arrays.append(np.array([[x[metric] if metric=='sd_difference' else max(x[metric])
                                    for x in series] for series in effects[clock]]))
        a,b=arrays;within=max(float(np.ptp(a,axis=0).max()),float(np.ptp(b,axis=0).max()))
        between=float(abs(a[0]-b[0]).max());peaks=[float(abs(x[0]).max()) for x in arrays]
        threshold=max(p['continuous_effect_floor'],p['uncertainty_multiplier']*(within+between))
        reconstructed=dict(primary_peak_by_clock=peaks,within_clock_variation=within,
            between_clock_effect_disagreement=between,reporting_threshold=threshold,
            resolved=bool(min(peaks)>threshold))
        assert reconstructed==audit['continuous_sensitivity'][metric]
        resolutions[metric]=reconstructed
    result=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),complete=True,numerical_passed=True,
        independent_histories=[1201],branch='control',source_audit_sha256=sha(ROOT/'review.json'),
        source_recovery_audit_sha256=sha(RECOVERY/'review.json'),current_verified_files=len(checked),
        verified_sha256=checked,summary_rows=rows,continuous_sensitivity=resolutions,
        onset_sensitivity=audit['onset_sensitivity'],final_profiles_identical_in_all_16_records=final_equal,
        transient_assignment_change_agreement=audit['assignment_change_agreement'],
        eligible_mothers=max(f['resolved_mothers'] for r in stats.values() for f in r['formation'].values()),
        all_pairs_pass=all(r['passed'] for r in audit['comparisons']),
        max_pair_log=max(r['max_log'] for r in audit['comparisons']),
        max_clock_errors={k:max(r['errors'][k] for r in audit['clock_checks']) for k in audit['clock_checks'][0]['errors']},
        max_recovery_rss_gib=max(r['peak_rss_kib'] for r in recovery['internal_audits'])/1024**2,
        recovery_seconds=status['seconds'],completed_utc=status['updated_utc'])
    (HERE/'completed-summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('verified_sha256','onset_sensitivity','summary_rows')},indent=2))


if __name__=='__main__':summarize()
