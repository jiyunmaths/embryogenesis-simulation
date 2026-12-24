from panel import *
from PIL import ImageDraw
def masks():
 v={c:np.zeros((2,9,33,41),'u1') for c in 'ABCDEFGH'}
 for line in (P/'contours.txt').read_text().splitlines():
  if not line or line.startswith('#'):continue
  c,side,z,*s=line.split();pts=[tuple(map(int,k.split(','))) for k in s];assert len(pts)>=3
  sl=Image.new('L',(41,33));ImageDraw.Draw(sl).polygon(pts,fill=1);m=v[c]['LR'.index(side),int(z)];assert m.sum()==0;m[:]=np.asarray(sl)
 for a in v.values():assert not np.any(a[0]*a[1])
 return v
if __name__=='__main__':
 v=masks();np.savez_compressed(P/'reader_masks.npz',**v)
 lock([P/'native_lock.json',P/'contours.txt',P/'reader_masks.npz',P/'lock_masks.py'],'outline_lock.json')
