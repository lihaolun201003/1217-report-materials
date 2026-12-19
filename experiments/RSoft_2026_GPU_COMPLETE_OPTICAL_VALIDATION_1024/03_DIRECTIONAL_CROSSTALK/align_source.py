"""Prepare linear polarizations from a degenerate FemSIM fundamental pair.
Rotate within the true vector solution and compare the residual to exact mirror symmetry."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from projection import *
from scipy.linalg import eigh
def rotate(root,prefix,suffix):
 ne=[];base=[];heads=[];hashes={}
 for i in range(2):
  single=[];meta=[]
  for tag in g.q.COMPONENTS:
   fn=root/f'{prefix}_{tag}.m{i:02d}'
   x,y,data,head=g.field(fn);single.append(data);meta.append(head);hashes[fn.name]=sha(fn)
  ne.append(float(meta[0][2].split()[5]));base.append(single);heads.append(meta)
 assert abs(ne[0]-ne[1])<=1e-9
 L=np.stack(base);sel=[0,1,3,4];A=L[:,sel].reshape(2,4,-1);w0=g.weights(x,y)
 G=g.form(A,A,w0).real
 signs=np.array([-1,1,-1,1,-1,1])[:,None,None]
 Rr=L[:,:,::-1,:]*signs
 J=g.form(A,Rr[:,sel].reshape(2,4,-1),w0).real
 vals,vec=eigh((J+J.T)*.5,G)
 cases=[]
 folder=Path(suffix);folder.mkdir(exist_ok=True)
 for pol in range(2):
  v=np.einsum('i,ijkl->jkl',vec[:,pol],L)
  idx=np.unravel_index(np.argmax(abs(v[pol])),v[pol].shape)
  phase=np.sign(v[pol][idx].real);v*=phase
  expected=(1 if pol else -1)*v[:,::-1]*signs
  departure=norm(v-expected)/norm(v)
  assert departure<.015 and abs(vals[pol])>.98
  # Project the degenerate solution onto exact mirror parity, retain evidence for the tiny correction.
  out=.5*(v+expected)
  form=np.stack([out[k] for k in sel])
  flux=g.integrate(g.flux(form),x,y);out/=np.sqrt(flux)
  paths={}
  for j,tag in enumerate(g.q.COMPONENTS):
   dst=folder/f'mode_{tag}.m{pol:02d}'
   head=heads[pol][j];IM='OUTPUT_IMAG' in head[2];data=out[j].imag if IM else out[j].real
   assert norm((1j if IM else 1)*data-out[j])<1e-9
   with dst.open('w',encoding='ascii') as fp:
    fp.write('\n'.join(head)+'\n');np.savetxt(fp,data.T,fmt='% .11E')
   x1,y1,ver,_=g.field(dst);assert norm(out[j]-ver)<1e-9
   paths[dst.name]=sha(dst)
  cases.append(dict(pol=pol,coeff=(phase*vec[:,pol]).tolist(),neff=ne[pol],eigen=vals[pol],pre_projection_relative_defect=departure,relative_projection=norm(v-out)/norm(v),power=g.integrate(g.flux(out[sel]),x,y),major_fraction=norm(out[pol])**2/(norm(out[0])**2+norm(out[1])**2),output_sha=paths))
 save(folder/'projection.json',dict(source=str(root),sha=hashes,cases=cases,gram=G))
 print(suffix,[(r['pol'],r['major_fraction'],r['relative_projection']) for r in cases])
def main():
 rotate(R/'08_CROSSING_ANGLE_RESEARCH/mode','mode','old')
 rotate(R/'04_INTERLAYER_COUPLING/fem/ref_7m','out','new')
if __name__=='__main__':main()

