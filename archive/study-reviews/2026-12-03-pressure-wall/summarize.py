"""Extract comparable evidence windows; the whole-window decisions remain in verification.json."""
from shared import *
sys.path.insert(0,str(HERE))
from verify import cmp
def main(S):
    result={}
    for pref,arms in [('', ['prescribed','pressure','exterior','combined','stiffer_chamber','equal_head']),('direct_',['combined','pressure'])]:
        for arm in arms:
            runs={}
            for level in ['coarse','middle','fine','clock']:
                f=np.load(S/f'{pref}{level}_{arm}.npz');a=f['trace'];event=int(f['event']);h=a[a[:,0]<=7+1.e-8]
                runs[level]=h
                a1=a[:-1] if event in (1,2) else a
                result[pref+level+'_'+arm]=dict(last_t=a[-1,0],event=event,
                    cross_bracket=[a[-2,0],a[-1,0]] if event==1 else None,window=h[-1,0],
                    minimum_margin=h[:,1].min(),min_V=h[:,2].min(),net_transfer=h[-1,4],max_opening=h[:,3].max(),
                    peak_outer=h[:,-1 if pref else 17].max(),max_balance=a[:,12].max(),last_valid_margin=a1[-1,1],
                    last_valid_min_V=a1[-1,2],post_release=bool(h[-1,0]>=7-1e-8),net_at_end=a[-1,4])
            if arm=='combined' and pref:
                result['direct_loaded_refinements']={k:cmp(runs[k],runs['middle']) for k in ['fine','clock']}
    put(S/'windows.json',result)
if __name__=='__main__':main(Path(sys.argv[1]))
