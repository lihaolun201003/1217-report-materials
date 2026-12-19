from plate import *
sys.path.insert(0,str(H/'RSoft_OPTICAL_VALIDATION_PHASE5/G_fullwave_power_normalization'))
import reduce_g as gr
def load_one(d,k,j):
 cfg=load(d/'meta.json');scene=cfg['scene']
 entries=[];components=[]
 for tag in ('ex','ey','ez','hx','hy','hz'):
  name=f'out_m{scene}_f1_{tag}.dat'
  path=d/name;digest=sha(path)
  assert digest==j['outputs'][name]
  x,t,w=gr.field(path)[:3]
  assert np.isfinite(w).all() and w.shape==(301,301)
  components.append(w);entries.append(dict(task=k,component=tag,path=path.relative_to(R).as_posix(),sha256=digest))
 # RSoft theta=90 deg normal is +Y. Validate the sign of the monitor's second coordinate
 # against six independent P1/P2 complex phasors; evaluate both signs without fitting gain.
 qty=np.stack(components);checks=[]
 for probe in cfg['probes']:
  if probe['port'] not in ['P1','P2']:continue
  fname=f"out_m{probe['field']}_f1_ey.dat";assert sha(d/fname)==j['outputs'][fname]
  xx,yy,q=gr.field(d/fname)[:3]
  g0=q[np.ix_(np.argsort(abs(yy))[:2],np.argsort(abs(xx))[:2])].mean()
  z0=probe['xyz'][2]
  obs=[qty[1,np.argmin(abs(t-s*z0)),np.argmin(abs(x))] for s in (-1,1)]
  checks.append(dict(id=k,probe=probe['port'],z=z0,field=probe['field'],port_hash=j['outputs'][fname],port_amplitude=abs(g0),port_argument_deg=np.angle(g0,deg=True),error_negative=abs(obs[0]/g0-1),error_positive=abs(obs[1]/g0-1)))
 neg=np.max(v(checks,'error_negative'));pos=np.max(v(checks,'error_positive'))
 table(D/'scene_checks'/(k+'.csv'),checks)
 print('orientation',k,neg,pos)
 assert min(neg,pos)<.01 and max(neg,pos)>.15
 sign=-1 if neg<pos else 1
 z=sign*t;order=np.argsort(z);z=z[order];all_=qty[:,order,:]
 # Global complex power is a second sign/polarization check, no normalization of the display by this flux.
 flux=np.real(all_[0]*all_[4].conj()-all_[1]*all_[3].conj())
 phase=np.angle(np.mean(all_[1,1:,150]*all_[1,:-1,150].conj()))
 print('signed axial flux,phase/step',flux[:,150].mean(),phase)
 assert flux[:,150].mean()>0 and phase>0
 return cfg,x,z,all_,entries,checks
def labels(ax,angle):
 lim=27
 ax.set_xlim(-lim,lim);ax.set_ylim(-lim,lim)
 for a in (0,angle):
  co=np.cos(np.radians(a));si=np.sin(np.radians(a))
  s=np.linspace(-46,46,501)
  for side in [-3.5,3.5]:
   z=s*co-side*si;x=s*si+side*co
   # Remove boundary portions inside the union of the two cores.
   inside=(np.abs(x)<3.5) if a!=0 else (np.abs(x*np.cos(np.radians(angle))-z*np.sin(np.radians(angle)))<3.5)
   ax.plot(np.where(inside,np.nan,z),x,lw=.6,color='#C5E8EC',alpha=.77,dashes=(3,2))
 for idx,a in enumerate((180,0,angle,angle-180),1):
  zz=23.4*np.cos(np.radians(a));xx=23.4*np.sin(np.radians(a))
  ax.text(zz,xx,f'P{idx}',weight='bold',ha='center',va='center',color='white',fontsize=7.25,
          bbox=dict(fc='#0C2430',ec='#E3EEF4',alpha=.85,pad=.9,lw=.4))
 ax.set_xticks([-24,-12,0,12,24]);ax.set_yticks([-24,-12,0,12,24])
 ax.set_xlabel('z (μm)');ax.set_ylabel('x (μm)')
def assemble(rows,angle):
 key=f'F09_{angle:02d}deg_field'
 flags=[rows[(angle,lab)] for lab in ('on','off')]
 descriptors=[dict(id=k,sha_design=j['inputs']['design.ind'],hashes=rid(j['outputs'])) for k,d,j in flags]
 head=prepare(key,dict(manifest=descriptors),__file__)
 if not head:return
 m,X,Z,qa,fa,ca=load_one(flags[0][1],flags[0][0],flags[0][2])
 n,x,z,qb,fb,cb=load_one(flags[1][1],flags[1][0],flags[1][2])
 assert np.array_equal(X,x) and np.array_equal(Z,z) and m['active'] and not n['active']
 assert m['launch']==n['launch'] and m['ct']==n['ct'] and m['pml']==n['pml']
 out=datafiles(key)
 table(out/'inputs.csv',fa+fb);table(out/'axis_sign_checks.csv',ca+cb)
 def sq(w):return np.sum(np.abs(w[:3])**2,axis=0)
 ref=np.max(sq(qb));live=sq(qa)/ref;delta=sq(qa-qb)/ref
 # Preserve raw complex fields and exactly zero pixels in linear scale. Only rendering may saturate.
 np.savez_compressed(out/'planes.npz',x_um=X,z_um=Z,E2_live_over_peak=live,E2_difference_over_peak=delta,reference_peak=ref,active_EH=qa,blank_EH=qb,order=np.array(['Ex','Ey','Ez','Hx','Hy','Hz']))
 fig=plt.figure(figsize=(6.98,3.37),layout='constrained')
 fig.get_layout_engine().set(w_pad=.035,h_pad=.043,wspace=.048)
 axs=fig.subplots(1,2);stats=[]
 for ax,Y,lb,ub,step,title in zip(axs,[live,delta],[-48,-84],[0,-12],[12,18],[f'(a)   {angle}° crossing,  y = 0','(b)   Field difference from straight guide']):
  labels(ax,angle)
  ax.set_title(title,loc='left',fontsize=8.7)
  V=np.full_like(Y,-np.inf);np.log10(Y,out=V,where=Y>0);V*=10
  stats.append(dict(panel=title,actual_max_db=np.max(V),actual_min_nonzero_db=np.min(V[Y>0]),number_zero_pixels=np.sum(Y==0),display_min=lb,display_max=ub,pixels_below=np.sum(V<lb),pixels_above=np.sum(V>ub)))
  im=ax.imshow(np.maximum(V.T,lb),origin='lower',cmap='inferno',vmin=lb,vmax=ub,extent=[z[0]-.09,z[-1]+.09,x[0]-.09,x[-1]+.09],interpolation='nearest',aspect='equal',rasterized=True)
  cb=fig.colorbar(im,ax=ax,orientation='horizontal',aspect=32,pad=.07,fraction=.058,shrink=.93,ticks=np.arange(lb,ub+.01,step),extend='both')
  cb.set_label(('Squared field' if ax is axs[0] else 'Squared difference')+' / blank peak (dB)',fontsize=7.7)
 table(out/'display_limits.csv',stats)
 publish(fig,head,f'{angle}° 全域四端口原生复场','网格 0.18 μm，P1 入射，虚线为名义芯区边界。左侧为 y=0 平面上三个原生电场分量的平方模之和，右侧先将有臂与空白的复矢量逐点相减再取平方模。共用空白平面峰值归一化，色标范围不同。差场包括幅度、相位、辐射和导模变化，不能作为接收导模功率。六个独立端面复数读数用于检查 z 轴方向，色阶外数据保留在 NPZ。','03_DIRECTIONAL_CROSSTALK/jobs/farFull_'+str(angle)+'_180_P1_on 和 off 的六分量原生监视器数据')
def run():
 rows={}
 for k,d,j in jobs('port_farFull_%'):
  if k.startswith('port_farFull_') and (d/'meta.json').exists():
   meta=load(d/'meta.json')
   if meta.get('scene'):rows[meta['angle'],'on' if meta['active'] else 'off']=(k,d,j)
 for ang in (90,45,75,60):
  if all((ang,st) in rows for st in ('on','off')):assemble(rows,ang)
 catalog()
if __name__=='__main__':run()
