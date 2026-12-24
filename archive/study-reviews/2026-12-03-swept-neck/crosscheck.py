from kernel import *
def check(S):
    direct=S/'direct-crosscheck';out={}
    for lab in ['base','end2','end3','clock']:
        a=np.load(direct/(lab+'.npz'));b=np.load(S/(lab+'.npz'));nt=min(len(a['trace']),len(b['trace']))
        d={}
        for name in ['trace','section_rate','cut_rate']:
            v=a[name][:nt];w=b[name][:nt]
            if name=='trace':v,w=v[:,:14],w[:,:14] # iteration counts etc. algorithm dependent
            d[name]=float(np.max(abs(v-w)));np.testing.assert_allclose(v,w,atol=2e-8,rtol=2e-8)
        p=min(len(a['probe']),len(b['probe']));d['probe']=np.max(abs(a['probe'][:p]-b['probe'][:p]));assert d['probe']<1e-8
        out[lab]=dict(through_t=a['trace'][nt-1,0],n_steps=nt-1,max_abs_differences=d)
    put(S/'ordering_crosscheck.json',out)
if __name__=='__main__':check(Path(sys.argv[1]))
