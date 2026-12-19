"""Joint extraction, no re-launch or write to the historical tree. Keep direct, blank and noise separately."""
from pathlib import Path
import sys,traceback
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(V/'scripts'))
import exposure_check as e, escape_edges as ee,open_pair as op
def tagged(k,level,evidence,why):
 return dict(id=k,status=level,evidence=D.name+'/'+evidence,reason=why)
def index(k,d,m):
 c=m['geometry']; a=m['active'];x,y,n,z=e.read_field(d/'out.ipf')
 mid=np.mean(np.array(c['points']),axis=0)
 i,j=np.argmin(abs(y)),np.argmin(abs(x))
 r=n[np.argmin(abs(y-mid[1])),np.argmin(abs(x-mid[0]))]
 assert abs(z-c['L']/2)<.01 and 1.49998<=n.min() and n.max()<=1.50652
 assert abs(n[i,j]-1.5065)<.00002 and abs(r-(1.5065 if a else 1.5))<.00002
 return dict(id=k,source=c['source'],receiver=c['receiver'],active=a,tier=m['tier'],z_um=z,x_um=mid[0],y_um=mid[1],n_center=n[i,j],n_receiver=r,nmax=n.max(),nmin=n.min(),sha_ipf=sha(d/'out.ipf'))
def pair(c,t,a,b,ha,hb):
 assert np.array_equal(a[:,0],b[:,0])
 z=a[:,0];p=a[:,8:].sum(1)/a[0,4];q=b[:,8:].sum(1)/b[0,4]
 tail=z>=c['L']-25
 floor=max(np.ptp(p[tail]),q[tail].max());margin=db(p[-1]/floor) if floor else None
 i=c['source'];name=f'trace_{i}_{t}.npz'
 np.savez_compressed(D/name,live=a,blank=b)
 green=e.DEST/f'{i}_model.csv'
 baseline=db(float(read(green)[-1]['oddY_first_order'])) if green.is_file() else None
 return dict(source=i,receiver=c['receiver'],tier=t,length=c['L'],angle=c['heading_difference_deg'],dx0=c['points'][0][0],dy0=c['points'][0][1],dx1=c['points'][1][0],dy1=c['points'][1][1],oddY_initial=a[0,4],active_db=db(p[-1]),blank_db=db(q[-1]),tail_noise_db=db(floor),margin_db=margin,whole_peak_blank_db=db(max(q)),all_path_margin_db=db(p[-1]/max(q)) if max(q)>0 else None,green_odd_db=baseline,difference_db=db(p[-1])-baseline if baseline else None,passed_10dB=bool(margin and margin>=10),active_mon_sha256=ha,blank_mon_sha256=hb,trace=name,native='BeamPROP local Y-odd input only',absolute_port=False)
def exit_sample(k,d,j):
 m=load(d/'original.json');u=m['settings'];mode=u['mode']
 assert sha(d/'design.ind')==m['design_sha256'] and sha(d/'incident.fld')==u['parent_field']
 parent=ee.S/u['parent']; assert sha(parent/'out.mon')==u['original_monitor']
 old=np.loadtxt(parent/'out.mon',skiprows=5)[-1]
 a=np.loadtxt(d/'out.mon',skiprows=5); assert a.shape[1]==8 and np.isfinite(a).all() and np.all(np.diff(a[:,0])>0) and abs(a[-1,0]-6000)<.01
 if mode!='ftbc':
  n=193+int(ee.ALL[mode]*8)
  dims=[tuple(map(int,x)) for x in re.findall(r'NX=(\d+),? NY=(\d+)',(d/'log.txt').read_text(errors='replace'))]
  assert dims==[(193,193),(n,n)],dims
 else:assert 'BC_FTBC' in (d/'design.ind').read_text()
 scale=old[2]/a[0,2];w=a[:,2]*scale;g=a[:,[1,3,4]].sum(axis=1)*scale
 dist,res,raw,ratio,border=ee.decompose(d/'out.fld',a[-1],scale)
 closest=min(abs(res.sum()-raw),abs(border['delta_inner']))
 assert closest<5e-6 and np.all(g>0)
 f=lambda r:np.sqrt(r[[1,3,4]]/r[2])*np.exp(1j*np.deg2rad(r[5:]-r[5]))
 jump=max(abs(f(old)-f(a[0])))
 data=dict(id=k,name=u['name'],mode=mode,scale=scale,seam_complex_max=jump,guided_seam_db=-db(g[0]/old[[1,3,4]].sum()),end_guided=g[-1],end_window=w[-1],end_fund=scale*a[-1,1],extension_change_dB=-db(g[-1]/g[0]),last_mm_span_db=10*np.ptp(np.log10(g[a[:,0]>=5000])),r_monitor=raw,r_projected=res.sum(),closest_abs=closest,escape=w[0]-w[-1],outside_6um=res[dist>6].sum()/res.sum(),**border,incident_sha=u['parent_field'],monitor_sha=sha(d/'out.mon'),field_sha=sha(d/'out.fld'))
 np.savez_compressed(D/(k+'_projection.npz'),dist=dist,residual=res)
 return data
def opened(status):
 saved=op.FOLDER
 folder=D/'open_boundary'/'joint';folder.mkdir(exist_ok=True)
 ready={};rows=[];sums=[];planes=[]
 for b in op.BOARDS:
  for t in op.SETTINGS:
   two=[]
   for lab in ['active','blank']:
    key=f'{b}_{t}_{lab}';d=D/'open_boundary'/key;orig=saved/(key+'.json')
    if (d/'evidence.json').exists() and (d/'task.json').is_file() and load(d/'task.json').get('state')=='COMPLETED':
     a=load(d/'evidence.json'); raw=d/'output.npz';assert a['raw_hash']==sha(raw);kind='resumed'
    elif orig.is_file():
     a=load(orig);raw=orig.with_suffix('.npz');assert sha(raw)==a['compressed_sha'];kind='historical'
    else:continue
    assert a['code']==sha(Path(op.__file__)) and a['key']==key
    f=folder/(key+'.npz')
    with np.load(raw,allow_pickle=False) as data:
     arr=data['samples'];assert np.all(np.diff(arr[:,0])>0) and np.isfinite(arr[:,1:5]).all()
     if not f.is_file():np.savez_compressed(f,samples=arr,wall_um=data['wall_um'])
     assert abs(db(np.sum(arr[-1,5:8]))-a['output_db'])<1e-6
    sums.append(dict(**a,origin=kind,local_summary_sha256=sha(f)))
    two.append(a)
   if len(two)!=2:continue
   op.FOLDER=folder
   try:r=op.compare(b,t,two)
   finally:op.FOLDER=saved
   rows.append(r)
   x,y=[np.load(folder/(a['key']+'.npz'))['samples'] for a in two]
   geom=load(op.D/op.BOARDS[b]/'C/projection.json')
   for ztag,z0 in [('entry',geom['prefix_um']),('common_end',geom['peel_um']),('plus_5mm',geom['peel_um']+5000),('receiver_end',x[-1,0])]:
    idx=int(np.argmin(abs(x[:,0]-z0)));win=abs(x[:,0]-x[idx,0])<=50.0001
    on=x[:,5:8].sum(1);off=y[:,5:8].sum(1);f=max(np.max(off[win]),np.ptp(on[win]))
    planes.append(dict(board=b,tier=t,port=ztag,s=x[idx,0],offset_um=x[idx,0]-z0,live_db=db(on[idx]),blank_db=db(off[idx]),noise_db=db(f),margin_db=db(on[idx]/f) if f>0 else None))
   for a in two:
    if (D/'open_boundary'/a['key']/'evidence.json').exists():
     status.append(tagged('open_'+a['key'],'PARTIALLY_VALIDATED' if (r['last_50um_margin_db'] or -1)>=10 else 'UNRESOLVED','open_pair_results.csv','全复场独立标量开边界。末端与分离过程分别判断，不外推绝对光端口。'))
 table(D/'open_individual.csv',sums);table(D/'open_pair_results.csv',rows);table(D/'open_ports.csv',planes)
def run():
 idx=[];stats=[];pairs=[];ex=[];inputs={};bad=[]
 for k,d,j in jobs():
  if not k.startswith(('exp_','exit_')):continue
  try:
   if k.startswith('exit_'):
    r=exit_sample(k,d,j);ex.append(r)
    stats.append(tagged(k,'PARTIALLY_VALIDATED' if r['last_mm_span_db']<=.005 else 'UNCONVERGED','exit_evidence.csv','出窗场接续和独立正交投影。'))
    continue
   m=load(d/'original.json');c=m['geometry'];assert sha(d/'design.ind')==m['history']['design_sha256'] and sha(d/'incident.dat')==m['mode']
   if k.startswith('exp_index'):
    idx.append(index(k,d,m))
    stats.append(tagged(k,'PARTIALLY_VALIDATED','exposure_index.csv','双芯折射率与空白截面核验。'))
   else:
    a=np.loadtxt(d/'out.mon',skiprows=5)
    assert np.isfinite(a).all() and a.shape[1]==11 and a[0,4]>.99 and abs(a[-1,0]-c['L'])<.01
    inputs.setdefault((c['source'],m['tier']),{})[m['active']]=(a,c,k,sha(d/'out.mon'))
  except Exception as e1:traceback.print_exc();bad.append([k,repr(e1)])
 for (i,t),s in inputs.items():
  if len(s)!=2:continue
  a,c,ka,ha=s[True];b,_,kb,hb=s[False];r=pair(c,t,a,b,ha,hb);pairs.append(r)
  for k in (ka,kb):stats.append(tagged(k,'PARTIALLY_VALIDATED' if r['passed_10dB'] else 'UNRESOLVED','exposure_pairs.csv','纯 Y-奇模局部转移。末 25 μm 与整段背景分列。'))
 table(D/'exposure_index.csv',idx);table(D/'exposure_pairs.csv',pairs);table(D/'exit_evidence.csv',ex)
 try:opened(stats)
 except Exception as e1:traceback.print_exc();bad.append(['open_pair',repr(e1)])
 table(D/'exposure.science.csv',stats);save(D/'checks.json',dict(index=len(idx),pairs=len(pairs),boundary=len(ex),errors=bad));print(len(stats),bad)
 assert not bad
if __name__=='__main__':run()

