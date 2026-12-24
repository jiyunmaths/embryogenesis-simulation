from assay import *
def main(S,mode):
    out=[]
    for name in IDS:
        m=movie(str(S),mode,name)
        for i,(iz,y,x) in enumerate(SITE):
            cent=np.array([iz,y-64,x-64])*SP
            pad=np.array([22.,35.,35.]);w0=tuple(slice(max(0,int(np.floor(a))),min(n,int(np.ceil(b))+1)) for a,b,n in zip((cent-pad)/SP,(cent+pad)/SP,m[0].shape))
            oo=np.array([a.start for a in w0])*SP;lab,info=segment(m[0][w0]);order=sorted(info,key=lambda j:(-info[j][0],j))
            row=dict(embryo=name,site=i,initial_candidates=len(order),frames=0,events=[],volumes_um3=[],initial_seeds_um=[],reason='fewer_than_two_candidates')
            if len(order)>=2:
                seeds=2*np.rint((np.array([info[j][1] for j in order[:2]])+oo)/2)
                w=window(m[0].shape,seeds);tr,v,c,why=track([segment(im[w]) for im in m],local_seeds(seeds,w))
                row.update(frames=len(tr),events=brackets(v),volumes_um3=v,reason=why,initial_seeds_um=seeds.tolist())
            out.append(row)
    put(S/f'{mode}_native.json',out)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2])
