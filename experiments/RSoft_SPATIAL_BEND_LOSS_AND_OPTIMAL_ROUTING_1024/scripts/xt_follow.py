"""Requested risk-directed native verification of the incident-power scenario.
Highest receiving-port hypothesis on each board, at two native discretizations.
Only the common straight has both guides. An identical blank is mandatory.
"""
from xt_history import OPTIONS,DEST,execute_aux,make,exact_source,seg,block,BFILES,dB,read_field
from xt_incident import *
import re

def settings(tag,level='s24w'):
    # This selection depends on predictions, not confirmation data.
    sr=cread(DEST/'incident'/(tag+'_'+level+'_events.csv'))
    hit=max((r for r in sr if r['aligned']=='True'),key=lambda r:float(r['path_power']))
    ref=cread(DEST/(tag+'_sections.csv'))[int(hit['section'])]
    a,b=load_routes(tag),[int(ref[k]) for k in ['i','j']]
    g,h=[assemble(a[k-1]) for k in b];m=match(g,h,ref)
    ia=0 if b[0]==int(hit['source']) else 1
    start,tail=cut([g,h][ia],m,'ij'[ia])
    length=m['shared_mm']*1000
    arm=start+[[length,0.,0.]]
    assert len(arm)<19
    assert abs(sum(v[0] for v in start)/1000-float(hit['entry_mm']))<1.e-6
    return hit,arm,length

def deck(arm,L,h,dz,pad,dx,dy,active):
    end=sum(b[0] for b in arm)
    before=end-L
    raw=exact_source(make(arm,dx=h,dz=dz,lead=0,pad=math.ceil(pad+max(abs(dx),abs(dy))+3))).decode()
    raw=raw.replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    def limits(r):return math.floor(min(0.,r)/h)*h-pad,math.ceil(max(0.,r)/h)*h+pad
    a,b=limits(dx);c,d=limits(dy)
    for name,v in dict(boundary_min=a,boundary_max=b,boundary_min_y=c,boundary_max_y=d).items():
        raw,n=re.subn('^'+name+r' = .+$',name+' = '+str(round(v,10)),raw,flags=re.M)
        assert n==1
    n=len(re.findall('^segment ',raw,re.M))+1
    inp={'begin.x':dx,'end.x':dx,'begin.y':dy,'end.y':dy}
    if not active:inp['profile_type']='PROF_INACTIVE'
    raw+='\n'+seg(n,before,end,**inp)+f'pathway 2\n\t{n}\nend pathway\n'
    for k in range(3):
        raw+=block(f'monitor {8+k}',dict(pathway=2,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[k],monitor_tilt=1))
    return raw.encode()

def pair(tag,tier,run):
    hit,arm,L=settings(tag)
    dx,dy=float(hit['dx_um']),float(hit['dy_um'])
    pre=sum(a[0] for a in arm)-L
    h,dz,pad=OPTIONS[tier];data=[];probes={};OUT=DEST/'incident';folders=[]
    case=dict(board=tag,tier=tier,h=h,dz=dz,pad=pad,source=int(hit['source']),victim=int(hit['victim']),
            pre_um=pre,dx=dx,dy=dy,length_um=L)
    name=f'probe_{tag}_{tier}'
    for index in [True,False]:
        for active in [True,False]:
            z=pre+.49*L
            src=deck(arm,L,h,dz,pad,dx,dy,active)
            desc=dict(**case,index=index,active=active)
            key=('index_' if index else 'beam_')+name
            if not run:
                dirs=[p.parent for p in (S/'xt_normal'/key).glob('*/*/execution.json') if (x:=jread(p))['design_sha256']==sha(src) and x['data']==desc and x['success']]
                if not dirs:print('planned',case);return
                d=dirs[0];meta=jread(d/'execution.json')
            else:
                args=['index_profile=1',f'domain_min={z:.10f}',f'domain_max={z:.10f}','slice_display_mode=DISPLAY_CONTOURMAPXY'] if index else [f'monitor_step_size={dz}']
                d,meta=execute_aux(key,src,desc,args=args,expected=['out.ipf'] if index else ['out.fld','out.mon'],label='xt_normal')
            assert meta['success'] and meta['design_sha256']==sha(src)
            if index:
                x,y,w,z0=read_field(d/'out.ipf')
                center=lambda a,b:w[np.argmin(abs(y-b)),np.argmin(abs(x-a))]
                assert abs(z0-z)<.05 and abs(center(0,0)-1.5065)<1e-5 and abs(center(dx,dy)-(1.5065 if active else 1.5))<1e-5
                probes['index_'+str(active)]=sha(d/'out.ipf')
            else:
                assert meta['outputs']['out.mon']==sha(d/'out.mon')
                mon=np.loadtxt(d/'out.mon',skiprows=5)
                assert abs(mon[-1,0]-L-pre)<dz+.01 and mon[0,1]>.9999 and mon.shape[1]==11 and np.isfinite(mon).all()
                data.append(mon);folders.append(d.relative_to(S).as_posix())
                probes['monitor_'+str(active)]=sha(d/'out.mon')
                (OUT/(name+'_'+str(active)+'.ind')).write_bytes(src)
    a,b=data
    assert np.array_equal(a[:,0],b[:,0])
    idx=np.searchsorted(a[:,0],pre)-1
    assert np.max(abs(a[idx,1:5]-b[idx,1:5]))<1.e-5
    y=a[:,8:11].sum(1);blank=b[:,8:11].sum(1)
    tail=a[:,0]>=a[-1,0]-25
    floor=max(blank[tail].max(),np.ptp(y[tail]))
    margin=dB(y[-1]/floor) if floor>0 else None
    sel=np.unique(np.r_[np.arange(idx,len(y),max(1,round(10/dz))),len(y)-1])
    np.savez_compressed(OUT/(name+'.npz'),active=a[sel],blank=b[sel],s_um=a[sel,0]-pre)
    return dict(**case,pre_odd_share=(a[idx,3]+a[idx,4])/a[idx,[1,3,4]].sum(),prediction_odd_share=hit['pre_odd_share'],
       conditional_local_model_db=hit['local_3_db'],active_db=dB(y[-1]),blank_db=dB(blank[-1]),floor_db=dB(floor),
       margin_db=margin,passes_contrast=bool(margin is not None and margin>10),active_path=folders[0],control_path=folders[1],**probes)
if __name__=='__main__':
    rows=[]
    for t in ['C','M']:
        for b in ['Z1778','Z2177']:
            r=pair(b,t,'--run' in sys.argv)
            if r:
                rows.append(r);print(utc(),b,t,r['active_db'],r['floor_db'],r['margin_db'],flush=True)
                cwrite(DEST/'incident'/'high_risk_controls.csv',rows)

