"""Prespecified out-of-basis superposition tests. Keep the six basis files untouched.
Source power ratio is defined in a flux-orthonormal Löwdin basis.
The transfer test uses only the measured incident vector, with no fitted scale.
"""
from remove_normalization import *
from poynting import g, np, norm
specifications={
 'p90':([.99,0,0,.01,0,0],[0,0,0,90,0,0],.12,11.42),
 'm90':([.99,0,0,.01,0,0],[0,0,0,-90,0,0],.12,11.44),
 'all':([.44,.23,.03,.12,.10,.08],[0,70,-16,137,52,-98],.12,11.46),
 'even':([0,.5,0,0,.5,0],[0,0,0,0,180,0],.12,12.48),
 'all_100':([.44,.23,.03,.12,.10,.08],[0,70,-16,137,52,-98],.10,14.75)
}
def build(choices):
 raw=[];ne=[];headers=[];hashes={}
 for l in range(6):
  single=[]
  for j,tag in enumerate(COMPONENTS):
   p=MODES/f'out_{tag}.m{l:02d}';x,y,v,head=g.field(p)
   if l==0:headers.append(head)
   hashes[p.name]=sha(p);single.append(v)
  ne.append(float(head[2].split()[5]));raw.append(np.stack(single))
 X=np.stack(raw);A=X[:,[0,1,3,4]].reshape(6,4,-1)
 w=g.weights(x,y);G=g.form(A,A,w)
 u,V=np.linalg.eigh(G);assert min(u)>0 and norm(G-G.conj().T)<1.e-8
 B=(V/np.sqrt(u))@V.conj().T
 assert norm(B.conj().T@G@B-np.eye(6))<1.e-9
 output=[]
 for key in choices:
  power,angle,grid,prio=specifications[key];assert abs(sum(power)-1)<1.e-10
  coef=np.sqrt(power)*np.exp(1j*np.radians(angle));vec=B@coef
  v=np.einsum('k,kabc->abc',vec,X);a=v[[0,1,3,4]].reshape(1,4,-1)
  flux=g.form(a,a,w)[0,0];assert abs(flux-1)<1.e-9
  pol=int(norm(v[1])>norm(v[0]))
  job=make('holdout_'+key,2,2,0,ported='FILE',mode=0,pol=pol,h=grid,ct=190,prio=prio)
  d=R/job['cwd'];f=d/'design.ind';text=f.read_text(encoding='ascii')
  assert text.count('mode_')==2
  outputs={};residual=[];weighted=float(np.dot(power,ne))
  for j,tag in enumerate(COMPONENTS):
   p=d/f'mix_{tag}.m00';head=headers[j].copy()
   parts=head[2].split();parts[4]='OUTPUT_AMP_PHASE_3D';parts[5]=f'{weighted:.12f}'
   head[2]=' '.join(parts)
   with p.open('w',encoding='ascii') as f0:
    f0.write('\n'.join(head)+'\n')
    z=v[j].T;np.savetxt(f0,np.stack((abs(z),np.angle(z,deg=True)),-1).reshape(len(x),-1),fmt='%.12E')
   xx,yy,data,_=g.field(p);assert np.array_equal(x,xx) and np.array_equal(y,yy)
   residual.append(norm(data-v[j])/norm(v[j]));assert residual[-1]<1.e-10
   outputs[p.name]=sha(p)
  f.write_text(text.replace('mode_','mix_'),encoding='ascii')
  m=load(d/'meta.json')
  save(d/'meta.json',dict(m,mix_fraction=sum(power[2:]),mix_power=power,mix_phase_deg=angle,mix_coefficient=np.stack((vec.real,vec.imag),-1),requested_xpol=pol==0,
    mix_definition='Löwdin flux orthonormalized reference modes; test only, no single eigenvalue; header uses weighted effective index',weighted_header=weighted,
    on_file_power=flux.real,reload_error=residual,source_files=hashes,generated_files=outputs,gram_spectrum=u))
  output.append(job)
 name='_'.join(choices)
 atomic(D/('holdout_'+name+'.queue.jsonl'),lambda f:f.write_text(''.join(json.dumps(j)+'\n' for j in output)))
 print('input files reproduced; scheduled',choices)
if __name__=='__main__':build(sys.argv[1:])

