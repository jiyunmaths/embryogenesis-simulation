"""CPU-only decomposition of accepted endpoint association; no forward solve."""
import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import itertools
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
from embryo.contact_organization import COMPONENTS, decompose
from embryo.division_feedback_assays import family_measurement

DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')
DEFAULT = DATA/'contact-organization-decomposition'
SOURCES = {
    '1202': dict(assessment=str(REPO/'archive/study-reviews/2026-11-06-division-feedback/review.json'),
                 protocol=str(DATA/'whole-generation-feedback-h1202/protocol.json')),
    '1203': dict(assessment=str(DATA/'whole-generation-feedback-h1203-optimized-resume/assessment.json'),
                 protocol=str(DATA/'whole-generation-feedback-h1203-optimized-resume/protocol.json'))}


def read(path): return json.loads(Path(path).read_text())
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def now(): return datetime.now(timezone.utc).isoformat()


def write(path, value):
    def plain(x):
        if isinstance(x, np.generic): return x.item()
        if isinstance(x, dict): return {k: plain(v) for k,v in x.items()}
        if isinstance(x, (tuple,list)): return [plain(v) for v in x]
        return x
    path = Path(path); tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(plain(value), indent=2, allow_nan=False)+'\n'); tmp.replace(path)


def accepted(source):
    doc = read(source['assessment'])
    assert doc['complete'] and doc['aggregate_accepted'] and doc['primary_resolved']
    return doc, doc.get('registered_assessment', doc)


def verify(p):
    for file, digest in p['pinned_sha256'].items():
        assert sha(file) == digest, file


def arm_root(p, feedback, branch):
    if feedback == 'off': return Path(p['config']['root'])/branch
    return Path(p['on_baseline']) if branch == 'no_division' else Path(p['on_root'])/'division'


def prepare(root):
    if root.exists(): raise FileExistsError(root)
    pins = {}; sources = deepcopy(SOURCES)
    for history, source in sources.items():
        doc, a = accepted(source); p = read(source['protocol'])
        assert sha(source['protocol']) == a['protocol_sha256']
        aliases = doc.get('report_aliases', {})
        for file, digest in a['pinned_sha256'].items():
            actual = aliases.get(file, file)
            assert sha(actual) == digest, actual
            pins[actual] = digest
        source['declared_reporting_aliases'] = aliases
        source['arms'] = {f'{f}_{b}': str(arm_root(p,f,b))
                          for f in ('on','off') for b in ('no_division','division')}
        source['entries'] = {c: str(Path(p['source'])/c/'history.json') for c in ('fine','refined')}
        for file in (source['assessment'], source['protocol'], *source['entries'].values()): pins[file] = sha(file)
        for arm, folder in source['arms'].items():
            rp = Path(folder)/'references/protocol.json'; pins[str(rp)] = sha(rp)
    code = [Path(__file__), REPO/'embryo/contact_organization.py', REPO/'embryo/division_feedback_assays.py',
            REPO/'tests/test_contact_organization.py', HERE/'tests.log',
            REPO/'docs/contact_organization_decomposition.md']
    pins.update({str(p): sha(p) for p in code})
    protocol = dict(created_utc=now(), histories=[1202,1203], new_histories=0, sources=sources,
        endpoint=24., families=32, original_sister_exclusion=True, order_average=True,
        reference_pairs_per_branch=16, effect_floor=.01, uncertainty_multiplier=5.,
        reconstruction_limit=1e-12, endpoint_association_only=True,
        output_root=str(root), pinned_sha256=pins, no_forward_simulation=True)
    verify(protocol); root.mkdir(parents=True); (root/'sources').mkdir()
    for p in code: (root/'sources'/p.name).write_bytes(p.read_bytes())
    write(root/'protocol.json', protocol)
    write(root/'status.json', dict(state='prepared', created_utc=now(), protocol_sha256=sha(root/'protocol.json')))
    print(dict(prepared=str(root), pinned_inputs=len(pins)), flush=True)


def endpoint(source, history, clock, feedback, branch, accepted_values, entry):
    arm = feedback+'_'+branch; parent = Path(source['arms'][arm])
    folder = parent/f'h{history}_{branch}_{clock}'
    row = read(folder/'history.json')[-1]; assert row['time'] == 24.
    m = family_measurement(row, entry); expected = accepted_values['family_measurements'][clock][arm]
    assert m['families'] == expected['families']
    for name in ('N','graph','volume','sister_exclusion_mask'):
        np.testing.assert_allclose(m[name], expected[name], rtol=0, atol=1e-12)
    assert abs(m['moran_excluding_original_sisters']-accepted_values['primary_values'][clock][arm]) < 1e-12
    w = np.asarray(m['graph'])*np.asarray(m['sister_exclusion_mask'])
    references = []
    for ref in [j for j in read(parent/'references/protocol.json')['jobs'] if j['source'] == folder.name]:
        rf = parent/'references'/ref['key']; result = read(rf/'result.json'); assert result['passed']
        assert sha(rf/'samples.json') == result['files']['samples.json']
        matches = [s for s in read(rf/'samples.json') if s['time'] == 24. and s['ids'] == row['ids']]
        assert matches and all(s == matches[0] for s in matches)
        substitute = deepcopy(row); substitute['paths']['2']['concentrations'] = [matches[0]['concentrations']]
        rm = family_measurement(substitute, entry)
        references.append(dict(key=ref['key'], values=rm['N']))
    assert len(references) == 4
    return dict(families=m['families'], weights=w.tolist(), values=m['N'], references=references,
        original_sister_mask=m['sister_exclusion_mask'], source_folder=str(folder))


def summarize(history):
    clocks = history['clocks']; result = {}
    for component in COMPONENTS:
        timing = sum(abs(clocks['fine']['branches'][b]['components'][component]-
                         clocks['refined']['branches'][b]['components'][component]) for b in ('division','no_division'))
        solver = max(sum(clocks[c]['branches'][b]['reference_maximum'][component]
                         for b in ('division','no_division')) for c in clocks)
        threshold = max(.01, 5*max(timing, solver))
        effects = {c: clocks[c]['interaction_components'][component] for c in clocks}
        resolved = effects['fine']*effects['refined'] > 0 and min(abs(v) for v in effects.values()) > threshold
        result[component] = dict(interactions=effects, conservative_timestep_uncertainty=timing,
            conservative_solver_uncertainty=solver, resolution_threshold=threshold, resolved=resolved,
            signed_fraction_of_total={c: effects[c]/clocks[c]['total_interaction'] for c in clocks})
    return result


def plot(root, report):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    hs=list(report['histories']); colors=['#2a6f97','#e29538','#777777']
    fig,axes=plt.subplots(1,3,figsize=(14,4.5),gridspec_kw={'width_ratios':[1.15,1.15,1]})
    for i,h in enumerate(hs):
        d=report['histories'][h]
        for j,k in enumerate(('total','weights','chemical_values')):
            offset=(j-1)*.22
            vals=[d['clocks'][c]['total_interaction'] if k=='total' else d['clocks'][c]['interaction_components'][k]
                  for c in ('fine','refined')]
            axes[0].bar(i+offset, vals[1], .19, color=colors[j], label=k.replace('_',' ') if i==0 else None)
            axes[0].scatter([i+offset]*2, vals, s=17, facecolor='white', edgecolor='black', linewidth=.6,zorder=4)
        for j,k in enumerate(('shared_edges','gained_edges','lost_edges')):
            vals=[d['clocks'][c]['interaction_components'][k] for c in ('fine','refined')]
            axes[1].bar(i+(j-1)*.22, vals[1], .19,color=colors[j],label=k.replace('_',' ') if i==0 else None)
            axes[1].scatter([i+(j-1)*.22]*2,vals,s=17,facecolor='white',edgecolor='black',linewidth=.6,zorder=4)
    for ax in axes[:2]:
        ax.axhline(0,color='#333333',linewidth=.7); ax.set_xticks(range(len(hs)),hs); ax.set_xlabel('Developmental history')
        ax.spines[['top','right']].set_visible(False);ax.legend(fontsize=8,frameon=False)
    axes[0].set_title('A  Weight and chemical-value contributions',fontsize=10)
    axes[1].set_title('B  Weight contribution by modeled edge support',fontsize=10)
    axes[0].set_ylabel('Contribution to feedback × division interaction')
    rows=[]
    for h in hs:
        for b in ('no_division','division'):
            d=report['histories'][h]['clocks']['refined']['branches'][b]['support_counts']
            rows.append([h,'wave' if b=='division' else 'no division',*[d[k] for k in ('shared_edges','gained_edges','lost_edges')]])
    axes[2].axis('off');axes[2].set_title('C  Refined endpoint family-edge counts',fontsize=10)
    table=axes[2].table(cellText=rows,colLabels=['History','Condition','Shared','ON only','OFF only'],loc='center',cellLoc='center')
    table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.5)
    fig.text(.05,.02,'Bars: refined timestep; circles: both timesteps. Same 32 families and original sister exclusions. Endpoint arithmetic does not establish sorting.',fontsize=8)
    fig.tight_layout(rect=(0,.08,1,1));fig.savefig(root/'decomposition.png',dpi=180);fig.savefig(root/'decomposition.pdf');plt.close(fig)


def run(root):
    begin=time.monotonic();p=read(root/'protocol.json');verify(p)
    assert read(root/'status.json')['state']=='prepared'
    report=dict(created_utc=now(), protocol_sha256=sha(root/'protocol.json'),
                histories={}, no_forward_simulation=True, new_histories=0, causal_mediation_established=False)
    for history,source in p['sources'].items():
        _,a=accepted(source); h=dict(clocks={}, source_qualification=a['numerical_acceptance'])
        for clock in ('fine','refined'):
            entry=read(source['entries'][clock])[-1];assert entry['time']==16.2
            arms={f+'_'+b:endpoint(source,history,clock,f,b,a,entry)
                  for f in ('off','on') for b in ('no_division','division')}
            branches={}
            for b in ('no_division','division'):
                off,on=arms['off_'+b],arms['on_'+b]
                assert off['families']==on['families'] and off['original_sister_mask']==on['original_sister_mask']
                d=decompose(off['weights'],off['values'],on['weights'],on['values'])
                refs=[]
                for x,y in itertools.product(off['references'],on['references']):
                    case=decompose(off['weights'],x['values'],on['weights'],y['values'])
                    refs.append(dict(off=x['key'],on=y['key'],components=case['components']))
                d['reference_pairs']=refs
                d['reference_maximum']={k:max(abs(case['components'][k]-d['components'][k]) for case in refs) for k in COMPONENTS}
                assert len(refs)==p['reference_pairs_per_branch'];branches[b]=d
            interactions={k:branches['division']['components'][k]-branches['no_division']['components'][k] for k in COMPONENTS}
            total=branches['division']['total_difference']-branches['no_division']['total_difference']
            assert abs(total-a['primary_interaction'][clock])<p['reconstruction_limit']
            assert abs(interactions['weights']+interactions['chemical_values']-total)<p['reconstruction_limit']
            h['clocks'][clock]=dict(arms=arms,branches=branches,interaction_components=interactions,total_interaction=total)
        h['component_resolution']=summarize(h);report['histories'][history]=h
    verify(p);report.update(complete=True,reconstruction_passed=True,seconds=time.monotonic()-begin,completed_utc=now())
    write(root/'report.json',report);plot(root,report)
    write(root/'status.json',dict(state='complete_pending_independent_audit',passed=True,
        report_sha256=sha(root/'report.json'),seconds=time.monotonic()-begin,updated_utc=now()))
    print({h:{k:v['interactions'] for k,v in d['component_resolution'].items()}
           for h,d in report['histories'].items()},flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--output',type=Path,default=DEFAULT);args=parser.parse_args()
    {'prepare':prepare,'run':run}[args.action](args.output.resolve())
