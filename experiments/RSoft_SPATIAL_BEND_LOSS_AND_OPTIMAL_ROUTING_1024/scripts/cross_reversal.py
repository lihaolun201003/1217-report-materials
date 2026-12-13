"""Arc/arc event 581. Exchange entrance and exit distances independently.
The two primary-aligned experiments are z reflections of each other. Pair
fundamental-to-fundamental powers at swapped planes, and *separately* inspect
the straight-mode guided sum. The latter has no identical reciprocity test.
"""
from cross_curves import *
Q=OUT/'swapped'
QNAME='swapped_ports'
STEP=.35
GRID={.25:(22,26,30,34),.175:(26,34)}
def prior():
    rows=cread(OUT/'event_581.csv')+cread(OUT/'supplementary.csv')
    q={(float(r['dx']),int(r['span']),r['source']):r for r in rows if
        r['tilt']=='True' and r['curved']=='True' and float(r['dz'])==STEP}
    assert len(q)==12
    # For this specific pair the two controls differ only in the unused
    # geometry and its own monitor. All primary powers and the window agree.
    for dx,spans in GRID.items():
        for u in spans:
            a,b=[read_monitor(S/q[dx,u,s]['control']) for s in 'ab']
            assert np.array_equal(a[:,:5],b[:,:5])
    return q
def deck(s,active,dx,uin):
    # Pre-existing 34 um file defines the positive-z end. Import the
    # other end from the pre-existing smaller file at the very same arc.
    initial,L0=design(s,True,active,dx,STEP,True,uin)
    final,L1=design(s,True,active,dx,STEP,True,34)
    z=.5*(L0+L1)
    body='launch_align_file = 1\n'+final.decode('ascii')
    for j in [1,2]:
        seg=rf'(?ms)^segment {j}\n.*?^end segment'
        a=re.search(seg,initial.decode('ascii'))[0]
        b=re.search(seg,body)[0];v=b
        for k in ['begin.x','arc_iangle']:
            pattern=re.escape(k)+r' = [\d.e+-]+'
            v,count=re.subn(pattern,re.search(pattern,a)[0],v)
            assert count==1
        v,count=re.subn(r'end\.z = [\d.e+-]+',f'end.z = {z:.12f}',v)
        assert count==1
        # Recover the same circle and position of the intersection.
        def get(k):return float(re.search(re.escape(k)+r' = ([\d.e+-]+)',v)[1])
        R=get('arc_radius')
        t=math.radians(get('arc_iangle'));w=math.radians(get('arc_fangle'))
        cx=get('begin.x')+R*math.cos(t);cz=-R*math.sin(t)
        assert abs(math.hypot(cx,L0/2-cz)-R)<1.e-7
        assert abs(get('end.x')+R*math.cos(w)-cx)<1.e-7
        assert abs(get('end.z')-R*math.sin(w)-cz)<1.e-7
        body=body.replace(b,v)
    return body.encode('ascii'),L0/2,L1/2
def study():
    work=[]
    for dx,spans in GRID.items():
        for u in spans[:-1]:
            for s,active in [('a',False),('a',True),('b',True)]:
                raw,l,r=deck(s,active,dx,u)
                work.append((raw,dict(dx=dx,dz=STEP,span_in=u,span_out=34,arm=s,pair=active,entry_um=l,exit_um=r)))
    assert len(work)==12
    protocol=Q/'protocol.json'
    spec=dict(purpose='Retrospective investigation of guided-order reversal. All 4x4 span combinations and a second grid at 26,34.',
        test='absolute swapped fundamental loss difference <0.005 dB. Guided forward sum reported separately.',
        work=[{**meta,'sha256':sha(raw)} for raw,meta in work])
    if protocol.exists():assert jread(protocol)['spec']==spec
    else:jwrite(protocol,dict(utc=utc(),spec=spec))
    return work

def compute(work,run):
    q=S/'queues'/QNAME
    q.mkdir(exist_ok=True,parents=True)
    if run and not (q/'limit.txt').exists():(q/'limit.txt').write_text('15')
    results={}
    for raw,m in work:
        name='rev'+str(m['span_in'])+m['arm']+('_pair' if m['pair'] else '_control')
        if run:
            d,r=execute_aux(name,raw,m,args=[f'monitor_step_size={STEP}'],label=QNAME)
        else:
            f=[u for u in (S/QNAME/name).glob('*/attempt-*/execution.json')
               if jread(u)['success'] and jread(u)['design_sha256']==sha(raw)]
            if not f:continue
            d=f[-1].parent;r=jread(f[-1])
        assert r['success'] and sha(d/'design.ind')==r['design_sha256']==sha(raw)
        assert all(r['outputs'][f]==sha(d/f) for f in ['out.mon','out.fld'])
        p=read_monitor(d)
        assert p[0,1]>.9995 and abs(p[-1,0]-m['entry_um']-m['exit_um'])<STEP+.001
        (Q/(name+'_'+str(m['dx'])+'.ind')).write_bytes(raw)
        results[m['dx'],m['span_in'],m['arm'] if m['pair'] else 'ref']=d
    return results
def summarize(sources,out):
    checks=[];values=[];cmp={};tails=[]
    k=float(EVENT['kappa_a_um_inv'])
    for dx,spans in GRID.items():
        for u in spans:
            for s in 'ab':
                row=sources[dx,u,s];a0=S/row['raw'];r0=S/row['control']
                for name,col in [(a0,'pair_sha256'),(r0,'control_sha256')]:assert sha(name/'out.mon')==row[col]
                if u==34:d=a0;ref=r0
                else:d=out[dx,u,s];ref=out[dx,u,'ref']
                a=read_monitor(d);b=read_monitor(ref)
                assert np.array_equal(a[:,0],b[:,0]) and min(a[0,1],b[0,1])>.9995
                h=float(row['expected_um'])/2
                for device,earlier,active in [(d,a0,True),(ref,r0,False)]:
                    p=read_monitor(device);q=read_monitor(earlier)
                    assert np.array_equal(q[:,0],p[:len(q),0])
                    raw=restore(device,k,h,1.5)
                    pitch=abs(p[:len(q),1:5]-q[:,1:5])
                    checks.append(dict(dx_um=dx,entry=u,arm=s,pair=active,start_fund=p[0,1],max_prefix_power_change=pitch.max(),
                          exit_fund_error_db=raw['error0_db'],exit_guided_error_db=raw['error3_db'],
                          file_sha256=sha(device/'out.fld'),monitor_sha256=sha(device/'out.mon'),
                          prefix_sha256=sha(earlier/'out.mon'),same_job=u==34))
                def loss(j):
                    return [10*np.log10(b[j,1]/a[j,1]),10*np.log10(b[j,[1,3,4]].sum()/a[j,[1,3,4]].sum())]
                for v in spans:
                    target=h+h*v/u
                    j=int(np.searchsorted(a[:,0],target+1e-9,side='right'))-1
                    assert 0<=target-a[j,0]<STEP+.001
                    z=loss(j);cmp[dx,u,v,s]=z
                    values.append(dict(dx_um=dx,entry=u,exit=v,incident=int(EVENT['route_'+s]),arm=s,readout_z_um=a[j,0],
                       target_z_um=target,undershoot_um=target-a[j,0],line=j+6,fund_db=z[0],guided_db=z[1],odd_X=a[j,3],
                       ref_odd_X=b[j,3],fund=a[j,1],ref_fund=b[j,1],window=a[j,2],ref_window=b[j,2],
                       source=d.relative_to(S).as_posix(),matched=ref.relative_to(S).as_posix(),
                       sha256=sha(d/'out.mon'),ref_sha=sha(ref/'out.mon')))
                # Dense post-cross samples are retained for the same launch.
                for j in np.flatnonzero(a[:,0]>=h+h*18/u)[::6]:
                    L0,L3=loss(j)
                    tails.append(dict(dx_um=dx,entry=u,arm=s,exit=u*(a[j,0]/h-1),line=j+6,fund_db=L0,guided_db=L3,
                         odd_X=a[j,3],odd_Y=a[j,4],fund=a[j,1],window=a[j,2]))
    pairs=[]
    for (dx,u,v,s),value in sorted(cmp.items()):
        if s=='b':continue
        a,b=np.array(value),np.array(cmp[dx,u,v,'b'])
        a1,b1=np.array(cmp[dx,v,u,'a']),np.array(cmp[dx,v,u,'b'])
        pairs.append(dict(dx_um=dx,entry=u,exit=v,fund_723=a[0],fund_743=b[0],guided_723=a[1],guided_743=b[1],
           delta_fund_db=a[0]-b[0],delta_guided_db=a[1]-b[1],swapped_fund_db=a[0]-b1[0],swapped_guided_db=a[1]-b1[1],
           swapped_pass=bool(abs(a[0]-b1[0])<.005)))
    assert len(values)==40 and len(pairs)==20
    for key,table in [('prefix_tests',checks),('observations',values),('swapped',pairs),('outgoing',tails)]:cwrite(Q/(key+'.csv'),table)
    for key in ['delta_fund_db','delta_guided_db','swapped_fund_db','swapped_guided_db']:
        print(key,min(r[key] for r in pairs),max(r[key] for r in pairs))
    print('accepted',sum(r['swapped_pass']for r in pairs),'prefix',max(r['max_prefix_power_change'] for r in checks))
if __name__=='__main__':
    src=prior();tasks=study()
    print('prior',len(src),'extra',len(tasks),flush=True)
    new=compute(tasks,'--run' in sys.argv)
    if '--final' in sys.argv:
        assert len(new)==len(tasks)
        summarize(src,new)

