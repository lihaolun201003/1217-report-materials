"""Additional native checks at peaks AND valleys selected by a separate propagator.
Not a blind model validation and not part of the discrete vertical-bend catalogue.
Uses existing straight references wherever their grid and launch match."""
from study_jobs import *
from vertical_modes import D,R
from lab import DECKS,raw_projection
from xt_native import execute_aux
from postbeam import db,read_field,powers,NR
from scipy.signal import find_peaks
import native_queue as nq
import re
STUDY=D/'extrema'
TIER={'cg':(.175,.5,24.5),'cf':(.125,.375,24.)}
ABC=[195,390,585]
def support():
    rows=[r for r in cread(D/'arclength_scan.csv') if r['anchor']=='False' and r['level']=='h28w']
    y=np.array([float(r['fund_db']) for r in rows])
    ids=[]
    for sign in [1,-1]:
        for i in find_peaks(sign*y,distance=58,prominence=.03)[0]:
            u=rows[i];L=int(float(u['half_arc_um']))
            h=float(u['height_um'])
            assert abs(vertical(h)[0][0]-L)<1.e-7
            ids.append(dict(id=f'vCheck_{L}',half_arc_um=L,height_um=h,feature='maximum' if sign==1 else 'minimum',
                 predicted_fund_db=y[i],compare_cartesian=L in ABC))
    ids.sort(key=lambda x:x['half_arc_um'])
    assert len(ids)==15 and [v['half_arc_um'] for v in ids[:3]]==ABC
    return ids

def frame():
    tasks=[]
    for t in 'MFU':
        for u in support():
            L=u['half_arc_um']
            # The symmetric construction is defined by this arc length.
            tasks.append(job(u['id'],[[L,0,1/R],[L,0,-1/R]],t,kind='diagnostic_vertical'))
    return tasks

def cartes(L,t,bent):
    raw=(DECKS/('50_'+('bend' if bent else 'straight')+'.ind')).read_text(encoding='ascii')
    dx,dz,pad=TIER[t]
    phi=L/R
    s=R*math.sin(phi);h=2*R*(1.-math.cos(phi))
    assert L in ABC
    a=math.degrees(phi)
    for k,v in dict(grid_size=dx,grid_size_y=dx,step_size=dz,boundary_min=-pad,
           boundary_max=math.ceil(h/dx)*dx+pad,boundary_min_y=-pad,boundary_max_y=pad,slice_output_format='OUTPUT_NONE').items():
        raw,n=re.subn(r'^'+k+' = .*$',k+' = '+str(v),raw,flags=re.M);assert n==1
    if bent:
        points=[[0.,0.,0.],[0.,100.,0.],[h/2.,100.+s,a],[h,100.+2*s,0.],[h,200.+2*s,0.]]
        for j in range(1,5):
            orig=re.search(rf'(?ms)^segment {j}\n.*?^end segment',raw)[0]
            block=orig
            for ia,name in [(j-1,'begin'),(j,'end')]:
                for k,val in zip(['.x','.z'],points[ia][:2]):
                    block,n=re.subn(re.escape(name+k)+r' = [-.\d]+',name+k+' = '+f'{val:.12f}',block);assert n==1
                if j in [2,3]:
                    key='arc_'+('i' if name=='begin' else 'f')+'angle'
                    block,n=re.subn(key+r' = [-.\d]+',key+' = '+f'{points[ia][2]:.12f}',block);assert n==1
            raw=raw.replace(orig,block)
        assert raw.count('arc_radius = 15000.0')==2
    else:
        raw,n=re.subn(r'end\.z = [-.\d]+',f'end.z = {200.+2.*L:.12f}',raw);assert n==1
    return raw.encode('ascii'),h,(200.+2.*s if bent else 200.+2.*L)

def registry(jobs):
    spec=dict(selection='15 h28w extrema above 0.03 dB prominence, 290 um minimum separation in half arc length',
        source_sha256=sha(D/'arclength_scan.csv'),all=support(),cartesian_half_arc_um=ABC,
        frame_sha256=[sha(q['design'].encode()) for q in jobs],
        cartesian_sha256=[sha(cartes(L,t,b)[0]) for L in ABC for t in TIER for b in (False,True)])
    p=STUDY/'protocol.json'
    if p.is_file():assert jread(p)['spec']==spec
    else:
        jwrite(p,dict(locked_utc=utc(),spec=spec))
        cwrite(STUDY/'selection.csv',support())
    print(utc(),len(jobs),'frame and',len(spec['cartesian_sha256']),'cartesian designs',uid(spec),flush=True)

def cartesian(run=False):
    q=S/'queues'/'vertical_peak';q.mkdir(parents=True,exist_ok=True)
    if run and not (q/'limit.txt').exists():(q/'limit.txt').write_text('15')
    rows=[]
    for L in ABC:
        for t,(dx,dz,pad) in TIER.items():
            vals=[];obs={}
            for bent in [False,True]:
                raw,h,extent=cartes(L,t,bent)
                role='bend' if bent else 'straight'
                name=f'L{L}_{t}_{role}'
                if run:
                    p,m=execute_aux(name,raw,dict(name=name,half=L,dx=dx,dz=dz,geometry=role,pad=pad,height_um=h),
                               label='vertical_peak',args=[f'monitor_step_size={dz}'])
                else:
                    found=[p for p in (S/'vertical_peak'/name).glob('*/attempt-*/execution.json') if jread(p)['design_sha256']==sha(raw) and jread(p)['success']]
                    if not found:break
                    p=found[-1].parent;m=jread(found[-1])
                assert m['success'] and m['design_sha256']==sha(raw)
                for z in ['design.ind','out.fld','out.mon']:assert m['outputs'][z]==sha(p/z)
                (STUDY/(name+'.ind')).write_bytes(raw)
                a=np.loadtxt(p/'out.mon',skiprows=5)
                assert a[0,1]>.9999 and np.isfinite(a).all() and np.all(np.diff(a[:,0])>0.)
                P=powers(a);assert np.max(P[:,1]-P[:,2])<.002
                f,g,w,z=raw_projection(p/'out.fld',h if bent else 0.)
                assert abs(z-a[-1,0])<.01 and abs(extent-z)<dz+.02
                vals.append([P[-1]/P[0],[f,g,w],P[-1-round(60/dz):]/P[0]])
                obs.update({role+'_path':p.relative_to(S).as_posix(),role+'_sha':m['outputs']['out.mon'],
                       role+'_field':m['outputs']['out.fld'],role+'_last_um':z,role+'_launch':a[0,1]})
            if len(vals)==2:
                p,f,last=[db(a,b) for a,b in zip(vals[1],vals[0])]
                obs.update(half_arc_um=L,height_um=h,tier=t,dx_um=dx,dz_um=dz,half_width_um=pad)
                for j,k in enumerate(['fund','guided','window']):
                    obs.update({k+'_db':p[j],k+'_field_db':f[j],k+'_tail_db':np.ptp(last[:,j]),k+'_projection_db':f[j]-p[j]})
                rows.append(obs)
                cwrite(STUDY/'cartesian.csv',rows)
                print(utc(),L,t,np.round(p,7),np.round(f-p,7),flush=True)
    return rows
def comparison():
    native={(q['id'],q['tier']):q for q in cread(NR/'beam_pairs.csv')}
    other={(int(r['half_arc_um']),r['tier']):r for r in cread(STUDY/'cartesian.csv')}
    assert len(other)==6
    values=[]
    for u in support():
        L=u['half_arc_um']
        for s in ['fund','guided']:
            attr=s+'_db'
            row={**u,'scope':s}
            for g in 'MFU':
                r=native[u['id'],g]
                assert int(float(r['length_um']))==2*L
                row.update({g+'_db':float(r[attr]),g+'_sha':r['monitor_sha256'],g+'_tail':float(r['monitor_shift_'+attr])})
            row.update(MF_db=row['F_db']-row['M_db'],FU_db=row['U_db']-row['F_db'])
            if s=='fund':row.update(U_minus_h28w_db=row['U_db']-u['predicted_fund_db'])
            if u['compare_cartesian']:
                row.update({t+'_db':float(other[L,t][attr]) for t in TIER})
                row.update(cf_minus_U_db=row['cf_db']-row['U_db'],cf_minus_cg_db=row['cf_db']-row['cg_db'])
            values.append(row)
    assert len(values)==30
    cwrite(STUDY/'paired.csv',values)
    for g in ['MF_db','FU_db','U_minus_h28w_db','cf_minus_U_db','cf_minus_cg_db']:
        print(g,max(abs(v[g]) for v in values if g in v))
if __name__=='__main__':
    a=frame();registry(a)
    if '--frame' in sys.argv:
        q=S/'queues'/'vertical_extrema';q.mkdir(parents=True,exist_ok=True)
        if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
        for key in ['beam_mode','extension','joint_controls','history_checks','refine_numerics']:
            p=S/'queues'/key/'plan.json'
            if p.is_file():assert not set(v['name'] for v in jread(p)).intersection(v['name'] for v in a)
        nq.run(a,'vertical_extrema',15)
        assert all(nq.complete(v) for v in a)
    if '--cartesian' in sys.argv:assert len(cartesian(True))==6
    if '--final' in sys.argv:comparison()

