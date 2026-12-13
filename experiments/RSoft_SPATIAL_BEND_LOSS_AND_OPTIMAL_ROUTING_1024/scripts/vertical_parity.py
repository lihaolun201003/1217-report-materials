"""Physical vertical reflection of every height used in the laboratory table.
Positive and negative bends share the same real mode launch without offsets.
Mirror the *sampled* window, including the original fractional guard width.
"""
from lab import *
from lab_checks import charge
from collections import Counter
import re
PAR=CV/'symmetry'
LABEL='lab'
ORDER=[50,100,200,450,350,700,250,300,400,150]
def mirrored(h,shape):
    origin=DECKS/f'{h}_{shape}.ind'
    body=origin.read_text(encoding='ascii')
    def bound(k):return float(re.search(r'(?m)^boundary_'+k+r' = (.*)$',body)[1])
    a,b=bound('min'),bound('max')
    if shape=='straight' and abs(a+b)<1e-10:return None
    if shape=='bend':
        body,n=re.subn(r'((?:(?:begin|end)\.x|arc_[if]angle) = )([-0-9.]+)',lambda m:m[1]+str(-float(m[2])),body)
        assert n==12 and body.count('position_taper = TAPER_ARC')==2
    for k,x in [('min',-b),('max',-a)]:
        body,n=re.subn(r'^boundary_'+k+r' = .*$',f'boundary_{k} = {x}',body,flags=re.M)
        assert n==1
    body,n=re.subn(r'^slice_output_format = .*$',r'slice_output_format = OUTPUT_NONE',body,flags=re.M)
    assert n==1 and 'launch_type = LAUNCH_FILE' in body
    return body.encode('ascii')
def work():
    base={int(r['height_um']):r for r in cread(NR/'vertical_laboratory.csv')}
    assert set(ORDER)==set(base)
    jobs=[]
    for h in ORDER[1:]:
        for t in ['straight','bend']:
            body=mirrored(h,t)
            if body:
                name=f'VerticalNegative_{h}_{t}'
                meta=dict(height_um=-h,shape=t,paired=base[h]['id'],study='reflected_lab')
                jobs.append((h,t,name,body,meta))
    print(len(jobs),Counter(t for h,t,*_ in jobs),flush=True)
    assert len(jobs)==14
    data=dict(natural='all ten heights; reuse verified V50 reflection; common straight iff x interval is symmetric',
       rule='report both powers; per-height difference and per-plane differences; do not silently identify transforms',
       trials=[dict(**m,design_sha256=sha(b),positive_sha256=sha(DECKS/f'{h}_{k}.ind')) for h,k,n,b,m in jobs])
    p=PAR/'vertical_protocol.json'
    if p.is_file():assert jread(p)['spec']==data
    else:jwrite(p,dict(utc=utc(),spec=data))
    for h,t,name,raw,meta in jobs:(PAR/(name+'.ind')).write_bytes(raw)
    return jobs,base

def load(h,t,name,body,meta,run):
    if run:
        d,m=execute_aux(name,body,meta,args=['monitor_step_size=1'],label=LABEL)
    else:
        u=[x for x in (S/LABEL/name).glob('*/attempt-*/execution.json') if jread(x)['success'] and jread(x)['design_sha256']==sha(body)]
        if not u:return None
        d=u[-1].parent;m=jread(u[-1])
    assert m['success'] and m['design_sha256']==sha(body) and m['data']==meta
    assert all(m['outputs'][f]==sha(d/f) for f in ['design.ind','out.mon','out.fld'])
    return d

def match_field(a,b):
    # The absolute phase is irrelevant; remove a single global phase only.
    x,y,w,za=read_field(a/'out.fld')
    xx,yy,v,zb=read_field(b/'out.fld')
    assert w.shape==v.shape and za==zb and np.array_equal(y,yy)
    error=np.max(abs(x+xx[::-1]))
    assert error<1e-8
    dot=np.vdot(w,v[:,::-1])
    u=np.vdot(w,w).real;t=np.vdot(v,v).real
    return [abs(dot)**2/u/t,error,w.shape[1],w.shape[0]]

def compare(h,pos,ds):
    A=[];B=[];ext={}
    for t,old in [('bend','folder'),('straight','ref_folder')]:
        a=S/pos[old];b=ds[t]
        source,target=[np.loadtxt(w/'out.mon',skiprows=5) for w in (a,b)]
        for mat in (source,target):
            assert mat.ndim==2 and mat.shape[1] in (5,8) and np.all(np.isfinite(mat))
            assert np.min(mat[:,1:5])>=0 and np.all(np.diff(mat[:,0])>0)
        assert np.array_equal(source[:,0],target[:,0])
        ma,mb=powers(source),powers(target)
        assert min(ma[0,0],mb[0,0])>.9999
        # Cartesian z of the bend differs from the equal-arclength z
        # of the straight. Compare equal offsets from each port only.
        assert np.max(abs(np.diff(source[-76:,0])-1))<1e-8
        A.append(ma[-76:]/ma[0]);B.append(mb[-76:]/mb[0])
        ov,err,nx,ny=match_field(a,b)
        ext.update({t+'_'+k:v for k,v in dict(positive=a.relative_to(S).as_posix(),negative=b.relative_to(S).as_posix(),
           negative_sha=sha(b/'out.mon'),field_sha=sha(b/'out.fld'),positive_sha=sha(a/'out.mon'),common=a==b,
           max_mirror_coord_error_um=err,reflected_field_overlap=ov,raw_nx=nx,raw_ny=ny,
           min_launch_fund=min(ma[0,0],mb[0,0]),peak_abs_power_change=np.max(abs(ma-mb))).items()})
    A0=db(A[0],A[1]);B0=db(B[0],B[1])
    assert A0.shape==B0.shape
    out=[]
    for j,k in enumerate(['fund','guided','window']):
        assert abs(A0[-1,j]-float(pos[k+'_db']))<1.e-9
        out.append(dict(id=pos['id'],scope=k,dx_um=pos['dx_um'],dz_um=pos['dz_um'],
            positive_db=A0[-1,j],negative_db=B0[-1,j],end_delta_db=B0[-1,j]-A0[-1,j],
            largest_tail_station_delta_db=np.max(abs(B0[:,j]-A0[:,j])),rows=len(A0),**ext))
    return out
def main(run,final):
    jobs,base=work()
    counts=Counter();out=[]
    q=S/'queues'/LABEL;q.mkdir(exist_ok=True,parents=True)
    if run and not (q/'limit.txt').exists():(q/'limit.txt').write_text('15')
    for h in ORDER:
        p=base[h];d={'straight':S/p['ref_folder']}
        if h==50:
            old=next(z for z in cread(CV/'vertical_controls.csv') if z['test']=='reflected' and z['id']=='V50')
            d['bend']=S/old['bend_local']
            assert old['straight_local']==p['ref_folder'] and sha(d['bend']/'out.mon')==old['bend_sha256']
        for args in jobs:
            if args[0]==h:d[args[1]]=load(*args,run)
        if not d.get('bend') or not d['straight']:continue
        part=compare(h,p,d)
        out.extend(part)
        print(utc(),'reflected',h,np.round([r['end_delta_db'] for r in part],9),part[0]['bend_reflected_field_overlap'],flush=True)
        cwrite(PAR/'vertical_direction.csv',out)
    if final:
        assert len(out)==30
        print('max',max(abs(r['end_delta_db']) for r in out if r['scope']!='window'))
if __name__=='__main__':main('--run' in sys.argv,'--final' in sys.argv)

