"""Render observed windows without connecting unmeasured transition times.

Presentation only: the held plotter, scientific sources, readouts and recorded
measurements remain unchanged. Original figures are preserved before replacing
only figure three. This helper never integrates or computes new model outcomes.
"""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
from matplotlib.axes import Axes

REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
sys.path.insert(0,str(REPO))
NAMES = ['growing-identity-outcomes','growing-identity-preparations','growing-identity-trajectories']
OBSERVATIONS = np.array([90.,100.,150.,175.,200.])
LATE_OBSERVATIONS = np.array([150.,175.,200.])
FOOTER = ('Markers show ten-unit observations; no transition time is inferred between 100 and 150. '
          'The shaded interval denotes the imposed pulse.\n'
          'Vertical whiskers show daughter ranges at observed times. One example per arm; '
          'these are compartment splits, not 3D mechanics.')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def read(path):return json.loads(Path(path).read_text())


def exact_copy(source,destination):
    source,destination=Path(source),Path(destination);destination.parent.mkdir(parents=True,exist_ok=True)
    if destination.exists():
        if sha(source)!=sha(destination):raise ValueError('Original-render destination differs: '+str(destination))
    else:shutil.copy2(source,destination)
    if sha(source)!=sha(destination):raise ValueError('Original render was not preserved')


def exact_clock(value,expected):
    try:array=np.asarray(value,dtype=float)
    except (TypeError,ValueError):return False
    return array.shape==expected.shape and np.array_equal(array,expected)


def render(root,names=None):
    from benchmarks.stage_response import growing_identity_challenge_plot as held
    root=Path(root);names=list(NAMES if names is None else names)
    if len(names)!=3 or len(set(names))!=3 or any(Path(n).name!=n for n in names):
        raise ValueError('Exactly three distinct figure basenames are required')
    for base in (root,ARCHIVE):
        if (base/'presentation_render.json').exists():
            raise FileExistsError('Presentation receipt already exists: '+str(base/'presentation_render.json'))
    result,audit,verification,cfg=[read(root/name) for name in
        ('result.json','independent_audit.json','verification.json','registration.json')]
    if not(result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']):
        raise ValueError('Complete independently qualified and verified evidence required')
    sources=read(root/'sources.json')
    def verify_sources():
        for name,pin in sources.items():
            for base in (REPO,root/'source'):
                if sha(base/name)!=pin:raise ValueError('Frozen scientific source changed: '+str(base/name))
    verify_sources()
    figure_names=[name+'.'+ext for name in names for ext in ('png','svg')]
    before={name:sha(root/name) for name in figure_names}
    for name in figure_names:exact_copy(root/name,root/'initial-renders'/name)
    evidence=['registration.json','result.json','independent_audit.json','verification.json',
              'sources.json','targets100.npz','case_index.json']
    input_hashes={name:sha(root/name) for name in evidence}
    examples=0
    for context,count in held.ARMS:
        row=next(r for r in result['grouped_rows'] if
            (r['context'],r['population'],r['source_clock'],r['solver'])==(context,count,0,cfg['primary_solver']))
        examples+=bool(row['eligible_ids'])
    changes=dict(marker_series=0,daughter_range_whiskers=0,footer_replacements=0)
    original_plot,original_fill,original_save,original_names=Axes.plot,Axes.fill_between,held.save,held.NAMES
    def observed_markers(axis,*args,**kwargs):
        if len(args)>=2 and exact_clock(args[0],OBSERVATIONS):
            label=str(kwargs.get('label',''))
            if label not in ('G sham','N sham','G pulse','N pulse'):
                raise ValueError('Unexpected five-window plot series: '+label)
            if np.asarray(args[1]).shape!=(5,) or len(args)!=3 or args[2] not in ('--','-'):
                raise ValueError('The held five-window series signature changed')
            sham=label.endswith('sham');color=kwargs.get('color')
            updated=dict(kwargs);updated.pop('lw',None);updated.pop('linewidth',None)
            updated.update(linestyle='None',marker='o' if sham else 'D',markersize=7. if sham else 4.5,
                           markerfacecolor='none' if sham else color,markeredgecolor=color,markeredgewidth=1.1)
            changes['marker_series']+=1
            return original_plot(axis,args[0],args[1],**updated)
        return original_plot(axis,*args,**kwargs)
    def observed_ranges(axis,x,y1,y2=0,**kwargs):
        if exact_clock(x,LATE_OBSERVATIONS):
            lower,upper=np.asarray(y1,float),np.asarray(y2,float)
            if lower.shape!=(3,) or upper.shape!=(3,) or (upper<lower).any():
                raise ValueError('The held daughter-range signature changed')
            changes['daughter_range_whiskers']+=1
            return axis.errorbar(x,(lower+upper)/2,yerr=(upper-lower)/2,fmt='none',
                ecolor=kwargs.get('color'),elinewidth=1.15,capsize=3,capthick=1.15,alpha=.7,zorder=1)
        return original_fill(axis,x,y1,y2,**kwargs)
    def save_observations(fig,destination,name):
        if name==names[2]:
            found=[text for text in fig.texts if text.get_text().startswith('One illustration per arm, not an ensemble.')]
            if len(found)!=1:raise ValueError('The held figure-three footer changed')
            found[0].set_text(FOOTER);found[0].set_fontsize(8.5);found[0].set_y(.008)
            changes['footer_replacements']+=1
        return original_save(fig,destination,name)
    with tempfile.TemporaryDirectory(prefix='growing-identity-presentation-',dir='/tmp') as tmp:
        scratch=Path(tmp)
        # Scientific arrays are read through links; all temporary figure writes
        # go to scratch. Existing evidence in the study root is never edited.
        for path in root.iterdir():
            if path.name not in set(figure_names)|{'initial-renders'}:
                (scratch/path.name).symlink_to(path,target_is_directory=path.is_dir())
        try:
            Axes.plot,Axes.fill_between=observed_markers,observed_ranges
            held.save,held.NAMES=save_observations,names
            generated=held.plots(scratch)
        finally:
            Axes.plot,Axes.fill_between=original_plot,original_fill
            held.save,held.NAMES=original_save,original_names
        if generated!=names or changes!=dict(marker_series=4*examples,
                daughter_range_whiskers=2*examples,footer_replacements=1):
            raise ValueError('Unexpected presentation interception inventory: '+str(changes))
        # Only third-figure files are changed. Rerendered first/second figures
        # are discarded so their original bytes and first QA remain intact.
        for ext in ('png','svg'):shutil.copyfile(scratch/(names[2]+'.'+ext),root/(names[2]+'.'+ext))
    after={name:sha(root/name) for name in figure_names}
    if any(after[name]!=before[name] for name in figure_names[:4]):
        raise ValueError('First or second figure bytes changed')
    if any(sha(root/name)!=pin for name,pin in input_hashes.items()):
        raise ValueError('Scientific readouts or qualification receipts changed')
    verify_sources()
    for name in figure_names:shutil.copyfile(root/name,REPO/'docs/images'/name)
    receipt=dict(version='growing-identity-observed-window-render-v1',passed=True,
        utc=datetime.now(timezone.utc).isoformat(),input_hashes=input_hashes,
        original_figure_hashes=before,final_figure_hashes=after,
        preserved_original_hashes={name:sha(root/'initial-renders'/name) for name in figure_names},
        repository_figure_hashes={name:sha(REPO/'docs/images'/name) for name in figure_names},
        first_two_figures_byte_identical=True,changed_only_third_figure=True,
        scientific_sources_unchanged=True,frozen_source_hashes=sources,readouts_unchanged=True,
        examples=examples,interceptions=changes,footer=FOOTER,new_integrations=0,new_root_searches=0,
        scope='Presentation only. Distinct unconnected sham/pulse markers show measured windows. Vertical whiskers '
              'show daughter ranges; no onset or path between observed windows is inferred. The initial six '
              'figure files are preserved and the scientific plotter itself is unchanged.')
    for base in (root,ARCHIVE):
        path=base/'presentation_render.json'
        if path.exists():raise FileExistsError('Presentation receipt already exists: '+str(path))
        path.write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    return receipt


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root');args=parser.parse_args()
    print(json.dumps(render(args.root)))
