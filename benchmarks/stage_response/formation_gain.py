"""Saved-data cue-to-state diagnostic; fixed post-hoc rules, no new integration."""
from __future__ import annotations
import argparse,csv,json,shutil
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from embryo.network_formation import digest,read,require,write_new

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')


def selected_rows():
    rows=[];parents={}
    for name,sizes in [('formation-refinement-v1',[16]),('formation-cell-number-v1',[8,32])]:
        root=ROOT/name
        for f in ['result.json','independent_audit.json','registration.json']:parents[str(root/f)]=digest(root/f)
        require(read(root/'result.json')['numerical_checks_passed'] and read(root/'independent_audit.json')['passed'],'Unqualified source')
        for n in sizes:
            path=root/'result.json' if name=='formation-refinement-v1' else root/f'n{n}'/'result.json'
            parents[str(path)]=digest(path)
            rows += [dict(cells=n,source_result=str(path),**o) for o in read(path)['outcomes'] if o['variant']=='BDF' and o['seed'] is not None]
    require(len(rows)==240,'Duplicated or missing populations');return rows,parents


def analyze(rows):
    results=[];groups=[]
    for context,cut in [('well_mixed',.975),('local',.938)]:
        selected=[o for o in rows if o['context']==context]
        for n in [8,16,32]:
            for sigma in sorted({o['sigma'] for o in selected if o['cells']==n}):
                group=[o for o in selected if o['cells']==n and o['sigma']==sigma];counts=[]
                for o in group:
                    gain=np.array(o['weights']);N=np.array(o['final_band_codes'])==0;pred=gain<cut
                    counts.append(dict(seed=o['seed'],actual=int(N.sum()),predicted=int(pred.sum()),errors=int(np.count_nonzero(N!=pred)),rank_exact=bool(set(np.argsort(gain)[:N.sum()])==set(np.flatnonzero(N)))))
                groups.append(dict(context=context,cells=n,sigma=sigma,preparations=len(group),cell_observations=len(group)*n,actual_fraction=sum(v['actual'] for v in counts)/(len(group)*n),predicted_fraction=sum(v['predicted'] for v in counts)/(len(group)*n),errors=sum(v['errors'] for v in counts),exact_counts=sum(v['actual']==v['predicted'] for v in counts),draws=counts))
        group=[g for g in groups if g['context']==context];results.append(dict(context=context,gain_cut=cut,preparations=len(selected),cell_observations=sum(g['cell_observations'] for g in group),errors=sum(g['errors'] for g in group),exact_counts=sum(g['exact_counts'] for g in group),N_containing=sum(0 in o['final_band_codes'] for o in selected),rank_violations=sum(not v['rank_exact'] for g in group for v in g['draws'])))
    return dict(contexts=results,groups=groups,new_integrations=0,new_developmental_histories=0,thresholds_fitted_here=False,independent_prediction_validated=False,interpretation='Post-hoc thresholds supplied by the external review and evaluated on the same previously examined outcomes. High classification agreement is descriptive, not an identified universal threshold or independent causal proof.')


def run(root):
    root=Path(root);require(not root.exists(),'Preserve existing diagnostic');rows,parents=selected_rows();result=analyze(rows);root.mkdir(parents=True)
    write_new(root/'registration.json',dict(analysis_type='post-hoc saved-data diagnostic',parent_pins=parents,source_sha256=digest(__file__),threshold_origin='reviews/2026-11-11-claude-evening-updates-review.md; no new threshold optimization',conditions='Qualified n16 six-amplitude matrix plus n8/n32 two-amplitude matrix, BDF primary, zeros excluded; n16 not duplicated'))
    shutil.copyfile(__file__,root/'analysis_source.py');write_new(root/'result.json',result)
    with (root/'cells.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['cells','context','sigma','seed','cell_index','gain','band','normalized_G','normalized_N'])
        for o in rows:
            for i,x in enumerate(o['final_GNRE']):w.writerow([o['cells'],o['context'],o['sigma'],o['seed'],i,o['weights'][i],o['final_band_codes'][i],x[0]/2.202,x[1]/1.856])
    # A separate CSV calculation checks both the serialization and the summary counts.
    exported=list(csv.DictReader((root/'cells.csv').open()));verification=[]
    for summary in result['contexts']:
        data=[x for x in exported if x['context']==summary['context']];error=sum((float(x['gain'])<summary['gain_cut'])!=(int(x['band'])==0) for x in data)
        require(len(data)==summary['cell_observations'] and error==summary['errors'],'CSV summary mismatch');verification.append(dict(context=summary['context'],cell_observations=len(data),errors=error))
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    colors=['#346ea8','#bc5b39','#a2a2a2','#b594c7']
    for ax,(context,cut) in zip(axes,[('well_mixed',.975),('local',.938)]):
        for band in range(4):
            data=[x for x in exported if x['context']==context and int(x['band'])==band]
            if data:ax.scatter([100*(float(x['gain'])-1) for x in data],[float(x['normalized_N']) for x in data],s=11,alpha=.35,color=colors[band],label=['N-dominant','G-dominant','Coactive','Other'][band])
        ax.axvline(100*(cut-1),ls='--',color='black',lw=1);ax.set(title='Shared pool' if context=='well_mixed' else 'Local ring',xlabel='Reception gain deviation during cue (%)',ylabel='Final normalized N',ylim=(-.03,1.03));ax.grid(alpha=.15)
    axes[0].legend(fontsize=8);fig.suptitle('Post-hoc cue-to-state relationship; pooled cells are not independent replicates')
    for ext in ['png','pdf']:fig.savefig(root/f'gain-state.{ext}',dpi=170)
    plt.close(fig)
    write_new(root/'verification.json',dict(saved_csv_reconstruction=verification,cell_rows=len(exported),source_unchanged=digest(__file__)==read(root/'registration.json')['source_sha256'],parents_unchanged=all(digest(p)==h for p,h in parents.items()),new_integrations=0,plot_visually_inspected=False))
    files={str(p.relative_to(root)):dict(sha256=digest(p),bytes=p.stat().st_size) for p in sorted(root.iterdir()) if p.is_file()};write_new(root/'artifact_manifest.json',dict(files=files))
    print(json.dumps(result,indent=2));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);run(p.parse_args().output)
