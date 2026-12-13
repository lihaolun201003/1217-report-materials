"""Raw-field checks for the finite group of square-section frame transforms.

Only planar group sign and the isolated vertical S sign are reused in v3.
Spatial keys remain signed and include their pose-independent part definition.
No exchange of fixed polarizations when comparing the same physical laboratory axis.
"""
from polar_axis import plan,HC,LAB,POL
from study_jobs import sequence_batch
from postbeam import *
from collections import defaultdict
BASE='beam_mode'
@lru_cache(maxsize=256)
def get(tag,tier,label=BASE):
    items=list((S/label/tag/tier).glob('*/success.json'))
    if not items:return None
    x,=items
    a,d,r=valid_success(x)
    assert a['name']==tag and a['tier']==tier
    return dict(a=a,d=d,r=r)

def orientation(w,o):
    if o=='mx':return w[:,::-1]
    if o=='my':return w[::-1,:]
    if o=='rot90':return np.rot90(w,-1)
    assert o in ['repeat','xy','scalar']
    return w

def normalized_field(a,b,op):
    x,y,w,z=read_field(a/field_name(a));u,v,g,s=read_field(b/field_name(b))
    assert w.shape==g.shape and np.array_equal(x,u) and np.array_equal(y,v)
    assert np.max(np.abs(x+x[::-1]))<1.e-7 and np.max(abs(x-y))<1.e-7 and abs(s-z)<1.e-7
    w=orientation(w,op)
    c=np.vdot(w,g)/np.sqrt(np.vdot(w,w).real*np.vdot(g,g).real)
    assert abs(c)**2<=1.+1.e-12
    return abs(c)**2,np.angle(c,deg=True)

@lru_cache(maxsize=128)
def read_case(tag,tier,label=BASE):
    o=get(tag,tier,label)
    first='A_'+tag if tier=='repeat' else 'A'
    r=get(first,tier,LAB if tier in ['semiXU','semiYU'] else BASE)
    if o is None or r is None:return None
    v=o['a'];cfg=v['settings']
    assert not v['ref'] and r['a']['ref']
    for k in cfg:
        if k!='length_um':assert cfg[k]==r['a']['settings'][k],k
    data=compare(o['d'],r['d'],cfg.get('lead',100),cfg['length_um'],cfg['dz'])
    if tier=='repeat':assert abs(r['a']['settings']['length_um']-cfg['length_um'])<1.e-8
    assert data['input_fund']>.9999 and data['max_power_excess']<.002
    z=data['z_end_um'];assert abs(z-cfg['length_um'])<=cfg['dz']+.01
    return o['d'],r['d'],data,cfg
def raw_contrast(f,g,op):
    a,ar,A,c=f;b,br,B,d=g
    m=read_monitor(a);n=read_monitor(b)
    tr=read_monitor(ar);sr=read_monitor(br)
    assert np.array_equal(m[:,0],n[:,0]) and abs(c['length_um']-d['length_um'])<1.e-8
    x=tr[np.searchsorted(tr[:,0],m[:,0])];y=sr[np.searchsorted(sr[:,0],n[:,0])]
    assert np.array_equal(x[:,0],y[:,0]) and np.array_equal(n[:,0],y[:,0])
    p,q=powers(m),powers(n)
    px,qy=powers(x),powers(y)
    L=db(p,px);K=db(q,qy)
    overlap,phase=normalized_field(a,b,op)
    common=dict(length_um=c['length_um'],rows=len(L),port_z_um=m[-1,0],z_round_um=A['z_error_um'],
        overlap=overlap,field_phase_deg=phase,
        max_odd_power_err=np.max(abs(n[:,3:5]-(m[:,3:5][:,::-1] if op=='rot90' else m[:,3:5]))),
        largest_window_err=np.max(abs(m[:,2]-n[:,2])),normalized_source=A['input_fund'],normalized_target=B['input_fund'],
        file_a=a.relative_to(S).as_posix(),file_b=b.relative_to(S).as_posix(),
        monitor_a=sha(a/'out.mon'),monitor_b=sha(b/'out.mon'),field_a=sha(a/field_name(a)),field_b=sha(b/field_name(b)),
        reference_a=sha(ar/'out.mon'),reference_b=sha(br/'out.mon'))
    for j,s in enumerate(['fund','guided']):
        delta=K[:,j]-L[:,j];worst=np.argmax(abs(delta))
        sample=db(q[:,j],p[:,j]);r=db(qy[:,j],px[:,j])
        assert max(abs(delta-sample+r))<1.e-11
        assert max(abs(L[-1,j]-A[s+'_db']),abs(K[-1,j]-B[s+'_db']))<1.e-10
        yield dict(scope=s,nominal_db=L[-1,j],target_db=K[-1,j],delta_db=delta[-1],peak_abs_db=abs(delta[worst]),
          at_um=m[worst,0],reference_end_delta_db=r[-1],sample_end_delta_db=sample[-1],
          peak_abs_ref_delta_db=max(abs(r)),peak_abs_sample_delta_db=max(abs(sample)),
          first_reprojection_db=A['normalized_shape_'+s+'_db'],second_reprojection_db=B['normalized_shape_'+s+'_db'],**common)
def tasks(extra):
    for a in sequence_batch('symmetries'):
        op,id_=a['name'].split('_')
        yield 'scalar_square',op,(id_,'M',BASE),(a['name'],'M',BASE)
    for a in sequence_batch('reference_check'):
        if a['ref']:continue
        t=a['name'];yield 'exact_repeat','repeat',(t,'M',BASE),(t,'repeat',BASE)
    for a in sequence_batch('polarization'):
        if a['ref']:continue
        t,h=a['name'],a['tier'];yield 'vector_scalar_M','scalar',(t,'M',BASE),(t,h,BASE)
        if h=='semiX':yield 'axis_difference_M','xy',(t,h,BASE),(t,'semiY',BASE)
    if extra:
        for a in plan():
            if a['ref']:continue
            t,h=a['name'],a['tier']
            if h.endswith('U'):
                yield 'vector_scalar_U','scalar',(t,'U',BASE),(t,h,LAB)
                if h=='semiXU':yield 'axis_difference_U','xy',(t,h,LAB),(t,'semiYU',LAB)
                continue
            op,id_=t.split('_')
            inv={'semiX':'semiY','semiY':'semiX'}[h] if op=='rot90' else h
            yield 'vector_square',op,(id_,inv,BASE),(t,h,LAB)
def evaluate(final,extra=True):
    summary=[];results=[];todo=list(tasks(extra))
    for group,op,a,b in todo:
        f=read_case(*a);g=read_case(*b)
        if not f or not g:
            if final:raise ValueError([a,b])
            continue
        for row in raw_contrast(f,g,op):
            results.append(dict(test=group,id=a[0],transform=op,first_tier=a[1],target_id=b[0],second_tier=b[1],**row))
    print(utc(),len(results)//2,'of',len(todo),'paired controls')
    if not results:return
    cwrite(HC/'square_checks.csv',results)
    for s in ['fund','guided']:
        for key in sorted({x['test'] for x in results}):
            r=[x for x in results if x['scope']==s and x['test']==key]
            i=max(r,key=lambda a:abs(a['delta_db']))
            summary.append(dict(test=key,scope=s,count=len(r),min_delta_db=min(x['delta_db'] for x in r),
                max_delta_db=max(x['delta_db'] for x in r),max_abs_db=abs(i['delta_db']),worst=i['target_id'],
                peak_monitor_abs_db=max(x['peak_abs_db'] for x in r),peak_reference_abs_db=max(x['peak_abs_ref_delta_db'] for x in r),
                min_common_shape_overlap=min(x['overlap'] for x in r),
                max_reprojection_db=max(max(abs(x[k+'_reprojection_db']) for x in r) for k in ['first','second'])))
            print(s,key,len(r),'end %.8g, trace %.8g, overlap %.10g'%(abs(i['delta_db']),summary[-1]['peak_monitor_abs_db'],summary[-1]['min_common_shape_overlap']))
    cwrite(HC/'square_summary.csv',summary)
    by={(x['test'],x['id'],x['scope'],x['second_tier']):x for x in results}
    trend=[]
    for k,v in by.items():
        if k[0] not in ('vector_scalar_U','axis_difference_U'):continue
        m=by.get((k[0][:-1]+'M',k[1],k[2],k[3][:-1]))
        if not m:continue
        trend.append(dict(test=k[0][:-2],id=k[1],scope=k[2],axis=k[3][:-1],M_db=m['delta_db'],U_db=v['delta_db'],
             U_minus_M_db=v['delta_db']-m['delta_db'],max_projection_db=max(abs(q[i+'_reprojection_db']) for q in (m,v) for i in ['first','second'])))
    if trend:cwrite(HC/'axis_grid.csv',trend)
    if final:
        assert len(todo)==66 and len(results)==132 and len(trend)==36
        assert all(x['peak_monitor_abs_db']<.005 and x['min_common_shape_overlap']>.995
             for x in summary if x['test'] in ('scalar_square','exact_repeat'))
if __name__=='__main__':evaluate('--final' in sys.argv,'--basic' not in sys.argv)
