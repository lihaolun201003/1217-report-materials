"""Direct BPM control for the parallel section most sensitive to odd power.
Each launched route starts at its true input facet; the complete upstream
sequence is kept, followed by the exact common 6.75 mm flat section.
The second guide is included in this overlap only. No external lead is added.
A second control uses a calibrated odd launch confined to the parallel region.
"""
from xt_calibrated import corrected,cases,dB
from xt_native import execute_aux
from spatial import *
from beam import make,exact_source,seg,block,BFILES
from postbeam import read_field
import re
DEST=ROOT/'10_crosstalk_validation/modal'
OPTIONS={'C':(.35,1.,24.5),'M':(.25,1.,24.),'F':(.25,.5,24.),'pad':(.25,1.,30.),'U':(.20,1.,24.)}
def arm(rid):
    assert rid in [178,391]
    rr=routes(BOARDS['Z1778']);r=rr[rid-1]
    data=derive(r['parts'])
    c=cases()[f'{rid}_{569-rid}']
    start=np.array(c['center'])-[3.375,0,0];end=start+[6.75,0,0]
    candidates=[(i,q) for i,q in enumerate(data['analytic']) if q['kind']=='line3' and abs(q['t'][0]-1)<1.e-9 and q['p'][0]<=start[0]+1.e-8 and q['q'][0]>=end[0]-1.e-8]
    (j,line),=candidates
    assert math.dist(start[1:],line['p'][1:])<1.e-7
    seq=data['sequence'][:j]+[[math.dist(line['p'],end)*1000.,0.,0.]]
    p=np.array(c['path'])
    assert np.ptp(p[:,0])<1.e-6 and np.ptp(p[:,1])<1.e-6 and abs(p[-1,-1]-6750.)<1.e-6
    return seq,p[0,0],p[0,1]

def build(rid,tier,role,live):
    h,dz,pad=OPTIONS[tier]
    seq,dx,dy=arm(rid)
    if role in ('oddY','oddX'):
        mode=2 if role=='oddY' else 1
        c=cases()[f'{rid}_{569-rid}']
        design=corrected(c,h,dz,pad,live,0)
        b=design.replace(b'launch_file = basis0.dat',f'launch_file = basis{mode}.dat'.encode())
        assert b!=design
        return b,dict(length_um=6750.,before_um=0.,mode=mode,x=dx,y=dy)
    assert role=='prefix'
    L=sum(a[0] for a in seq);before=L-6750.
    raw=exact_source(make(seq,dx=h,dz=dz,lead=0,pad=math.ceil(pad+abs(dy)+2))).decode()
    raw=raw.replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    def limits(r):return (math.floor(min(0.,r)/h)*h-pad,math.ceil(max(0.,r)/h)*h+pad)
    a,b=limits(dx);c,d=limits(dy)
    for name,v in dict(boundary_min=a,boundary_max=b,boundary_min_y=c,boundary_max_y=d).items():
        raw=re.sub('^'+name+r' = .+$',name+' = '+str(round(v,10)),raw,flags=re.M)
    n=len(re.findall('^segment ',raw,re.M))+1
    geo={'begin.x':dx,'end.x':dx,'begin.y':dy,'end.y':dy}
    if not live:geo['profile_type']='PROF_INACTIVE'
    raw+='\n'+seg(n,before,L,**geo)+f'pathway 2\n\t{n}\nend pathway\n'
    for k in range(3):
        raw+=block(f'monitor {8+k}',dict(pathway=2,monitor_type='MONITOR_FILE_POWER',monitor_file=BFILES[k],monitor_tilt=1))
    return raw.encode(),dict(length_um=L,before_um=before,mode=0,x=dx,y=dy)

def one(rid,tier,role,active,index=False,run=True):
    src,q=build(rid,tier,role,active)
    h,dz,pad=OPTIONS[tier];folder='xt_history'
    meta=dict(rid=rid,neighbour=569-rid,tier=tier,dx=h,dz=dz,pad=pad,role=role,active=active,**q)
    tag=(f'check_' if index else 'bp_')+f'{rid}_{role}_{tier}'
    if index:
        z=q['before_um']+3375.
        args=['index_profile=1',f'domain_min={z:.10f}',f'domain_max={z:.10f}','slice_display_mode=DISPLAY_CONTOURMAPXY']
        expect=['out.ipf']
    else:
        args=[f'monitor_step_size={dz}']
        expect=['out.mon','out.fld']
    if run:
        p,r=execute_aux(tag,src,meta,args=args,expected=expect,label=folder)
        assert r['success']
    else:
        paths=[p.parent for p in (S/folder/tag).glob('*/*/execution.json') if (v:=jread(p))['data']==meta and v['design_sha256']==sha(src) and v['success']]
        if not paths:return None
        p=paths[0];r=jread(p/'execution.json')
    assert all(sha(p/k)==r['outputs'][k] for k in [*expect,'design.ind'])
    if index:
        x,y,ri,zz=read_field(p/'out.ipf')
        center=lambda a,b:ri[np.argmin(abs(y-b)),np.argmin(abs(x-a))]
        assert abs(zz-z)<.015 and abs(center(0.,0.)-1.5065)<1.e-5
        assert abs(center(q['x'],q['y'])-(1.5065 if active else 1.5))<1.e-5
        return r['outputs']['out.ipf']
    mon=np.loadtxt(p/'out.mon',skiprows=5)
    assert mon.shape[1]==11 and np.isfinite(mon).all() and abs(mon[-1,0]-q['length_um'])<dz+.02
    assert mon[0,[1,3,4][q['mode']]]>.997
    return mon,p,meta

def reduce_pair(rid,role,tier,run=False):
    hashes=[one(rid,tier,role,a,True,run) for a in (True,False)]
    vals=[one(rid,tier,role,a,False,run) for a in (True,False)]
    if None in hashes or any(v is None for v in vals):return
    (p,dp,a),(c,dc,b)=vals
    assert np.array_equal(c[:,0],p[:,0])
    k=np.searchsorted(p[:,0],a['before_um']);j=max(k-1,0)
    assert np.max(abs(p[j,1:5]-c[j,1:5]))<1e-5
    tx=p[j,3];ty=p[j,4];tf=p[j,1]
    den=c[0,[1,3,4]].sum()
    near=p[:,8:11].sum(1)/den;blank=c[:,8:11].sum(1)/den
    tail=p[:,0]>p[-1,0]-25
    floor=max(np.max(blank[tail]),np.ptp(near[tail]))
    rise=dB(near[-1]/floor) if floor>0 else None
    row=next(v for v in cread(DEST/'Z1778_sections.csv') if (v['i'],v['j'])==('178','391'))
    # For unknown relative phase between odd x/y, span both extremes.
    xx,xy,yy=[float(row[z]) for z in ('kxx_um_inv','kxy_um_inv','kyy_um_inv')]
    M=np.array([[xx,xy],[xy,yy]])
    eig,V=np.linalg.eigh(M)
    Y=(V*np.sin(eig*6750.))@V.T
    bounds=[np.linalg.norm(Y@np.sqrt([tx,ty])*1.)**2,np.linalg.norm(Y@(np.sqrt([tx,ty])*[1,-1]))**2]
    q0=tf*float(row['p0'])
    out=dict(**{k:v for k,v in a.items() if k!='active'},launch_projected=den,pre_z_um=p[j,0],pre_fund=tf,pre_oddx=tx,pre_oddy=ty,
           before_window=p[j,2],before_odd_share=(tx+ty)/(tx+ty+tf),active_norm=near[-1],control_norm=blank[-1],
           active_db=dB(near[-1]),blank_db=dB(blank[-1]),floor_db=dB(floor),margin_db=rise,
           active_oddX_db=dB(p[-1,9]/den),active_oddY_db=dB(p[-1,10]/den),active_fund_db=dB(p[-1,8]/den),
           conditionally_clear=bool(rise is not None and rise>=10),local_inference_only=True,
           coupled_lower_phase_db=dB((min(bounds)+q0)/den),coupled_upper_phase_db=dB((max(bounds)+q0)/den),
           independent_fraction_bound_db=dB(((tx+ty)*float(row['pOdd'])+q0)/den),
           active=dp.relative_to(S).as_posix(),control=dc.relative_to(S).as_posix(),active_mon_sha=sha(dp/'out.mon'),
           control_mon_sha=sha(dc/'out.mon'),active_index_sha=hashes[0],control_index_sha=hashes[1])
    sub=np.arange(k,len(p),max(1,round(10/a['dz'])))
    sub=np.unique(np.r_[sub,len(p)-1])
    np.savez_compressed(DEST/f'carrier_{rid}_{role}_{tier}.npz',stations_um=p[sub,0]-a['before_um'],active=p[sub],control=c[sub])
    return out
def plan():
    return [(178,'oddY','C'),(391,'prefix','C'),(178,'prefix','C'),
        (178,'oddY','M'),(391,'prefix','M'),(178,'prefix','M'),
        (178,'oddY','F'),(391,'prefix','F'),(178,'prefix','F'),
        (178,'oddY','pad'),(178,'oddX','M')]
def main(run):
    rows=[]
    for task in plan():
        r=reduce_pair(*task,run=run)
        if r:
            rows.append(r);print(task,r['before_odd_share'],r['active_db'],r['blank_db'],r['margin_db'],flush=True)
            cwrite(DEST/'upstream_control.csv',rows)
    return rows
if __name__=='__main__':main('--run' in sys.argv)

