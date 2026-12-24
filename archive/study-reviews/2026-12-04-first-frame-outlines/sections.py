from frames import *
def sections(code, points, tag):
 a=gaussian_filter(np.load(S/(code+'.npy')),(0,1.0,1.0));d=gaussian_filter(a,(0,7,7))
 hi=np.percentile(a,99.9)
 # A linear rendering and a local-detail rendering side by side, same mapping for all slices.
 vols=[np.uint8(255*np.clip((a+.25)/hi,0,1)), np.uint8(255*np.clip(.48+(a-d)/(.55*hi),0,1))]
 out=Image.new('RGB',(3*256*2,len(points)*(246+35)))
 for j,(z,y,x) in enumerate(points):
  for i,vol in enumerate(vols):
   raw=[vol[z],np.repeat(vol[:,y],6,axis=0),np.repeat(vol[:,:,x],6,axis=0)]
   for k,ra in enumerate(raw):
    im=Image.fromarray(ra[:246]).convert('RGB');dr=ImageDraw.Draw(im);cx,cy=[(x,y),(x,round(6*z+2.5)),(y,round(6*z+2.5))][k]
    for dx,dy in [(-1,0),(1,0),(0,-1),(0,1)]:dr.line((cx+12*dx,cy+12*dy,cx+17*dx,cy+17*dy),fill='cyan')
    px=(3*i+k)*256;py=j*(246+35);out.paste(im,(px,py));ImageDraw.Draw(out).text((px+3,py+247),f"{code} {'XY' if k==0 else ('XZ' if k==1 else 'YZ')}  z {z}, y {y}, x {x}",fill='white')
 out.save(S/(code+'_'+tag+'.jpg'),quality=95)
if __name__=='__main__':
 sections('K',[(16,182,115),(11,150,132),(15,116,152)],'sections')
 sections('L',[(13,147,78),(5,137,134),(24,154,205)],'sections')
 sections('J',[(17,204,86),(26,115,168),(15,125,83)],'sections')
 sections('M',[(9,92,141),(10,139,152),(18,125,159)],'sections')
