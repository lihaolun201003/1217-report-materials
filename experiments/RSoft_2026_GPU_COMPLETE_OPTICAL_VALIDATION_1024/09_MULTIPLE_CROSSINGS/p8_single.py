"""Additional primary/neighbor and projected-height controls. No link-budget interpretation here."""
from p8_geometry import *
CANDIDATES={'a':('G4',581,723),'b':('G4',581,743),'c':('G4',29,108),'d':('G4',29,336),
   'e':('variable_radius',406,742),'f':('variable_radius',406,976),
   'g':('variable_radius',417,795),'h':('variable_radius',417,976),'j':('variable_radius',54,414)}
def description(key,dx=.25,dz=.35,span=26.,tangent=False,height=0.,offset=0.,pad=0.,pade=2,boundary='BC_STBC',pml_um=None,mode=0):
    board,event,rid=CANDIDATES[key];r=events()[board,event,rid]
    assert r['k1_before']==r['k1_after']
    t=radians(float(r['folded_deg']))
    a,u,v=[float(r[k])*.001 if not tangent else 0. for k in ('k1_before','k2_before','k2_after')]
    L=max(span/tan(abs(t)),50.)
    # The beam is tangent to the source axis at the marker, allowing normal-width lab arcs.
    primary=axis(offset,L,0.,a,-height/2)
    secondary=axis(offset,L,t,u,height/2);last=axis(offset,L,t,v,height/2)
    assert max(abs(at(primary,v0)[2]) for v0 in (0,2*L))<min(float(r[k]) for k in ('primary_before_um','primary_after_um'))
    assert max(abs(at(secondary,0.)[2]),abs(at(last,2*L)[2]))<min(float(r[k]) for k in ('other_before_um','other_after_um'))
    xlim=max(51.,math.ceil(max(abs(at(secondary,0.)[0]),abs(at(last,2*L)[0]))+20.))
    separations=[math.hypot(at(primary,v0)[0]-at(q,v0)[0],height) for v0,q in ((0.,secondary),(2*L,last))]
    assert min(separations)>19.5
    return dict(family='single',board=board,event=event,incident=rid,neighbor=int(r['neighbor']),aliases=['variable_radius_508'] if event==29 else [],
       local_angle_deg=float(r['folded_deg']),alignment=int(r['alignment']),z_length_um=2*L,axes=[primary,secondary],last_axis=last,
       terminal_separation_um=separations,dx=dx,dz=dz,span=span,tangent=tangent,height_um=height,offset_um=offset,
       x_half_um=xlim+pad,y_half_um=25.+height/2+pad,pade=pade,boundary=boundary,pml_um=pml_um,split=u!=v,
       shape=r['shape'],launch_file='basis'+str(mode)+'.dat',mode=mode,geometry_reference_sha256=uid(r),
       physical=not tangent and height==0.,reported_neighbor='co-propagating' if r['alignment']=='1' else 'counter-oriented material arm')
def single_deck(m,live):
    raw=deck(m,[live],track_neighbor=not m['split'])
    if m['split']:
        # At #54 only the secondary material strip changes curvature at the crossing.
        assert m['axes'][0]['kappa_um_inv']==0. and m['event']==54
        L=m['z_length_um']/2
        outgoing=dict(m['last_axis'],z0=0.)
        first=segment(2,m['axes'][1],live,L)
        second=segment(3,outgoing,live,L)
        second=second.replace('begin.z = 0\n',f'begin.z = {L:.12f}\n').replace(f'end.z = {L:.12f}\n',f'end.z = {2*L:.12f}\n')
        old=segment(2,m['axes'][1],live,2*L)
        assert old in raw
        raw=raw.replace(old,first+'\n'+second)
    return raw
def intent():
    cases=[]
    def add(keys,variant,priority,**kw):
        for k in keys: cases.append((k,variant,priority,kw))
    # The coarse and fine a,c decks are the separately scheduled byte-for-byte migration replays.
    add('bd','m',18.1)
    add('bd','f',20.1,dx=.175,dz=.175)
    add('ac','x',22.1,dx=.125,dz=.175)
    add('ac','t',19.2,dx=.25,dz=.175)
    add('ac','w',19.3,pad=10.)
    add('ac','p',20.2,pad=10.,pml_um=7.5,boundary='BC_PML')
    add('ac','p5',20.3,pad=10.,pml_um=5.,boundary='BC_PML')
    add('ac','o',20.4,offset=.125)
    add('ac','q',20.5,pade=3)
    add('ac','l',21.1,span=34.)
    add('ac','oddx',22.2,mode=1)
    add('ac','oddy',22.3,mode=2)
    add('efghj','m',18.4)
    add('egj','s',18.5,tangent=True)
    add('efghj','f',21.3,dx=.175,dz=.175)
    add('egj','sf',21.4,dx=.175,dz=.175,tangent=True)
    # Height controls are spatial projections of an otherwise identical local junction.
    for hn in (10,25,50):
        add('a','y'+str(hn),20.+hn*.02,height=float(hn))
        add('a','z'+str(hn),22.+hn*.02,height=float(hn),dx=.175,dz=.175)
    add('ac','y50w',23.1,height=50.,pad=10.)
    add('c','y50',20.95,height=50.)
    add('c','z50',22.95,height=50.,dx=.175,dz=.175)
    return cases
def release():
    jobs=[];ledger=[];ids=set()
    for i,(label,variant,p,kw) in enumerate(intent()):
        m=description(label,**kw)
        prefix='s'+label+'_'+variant
        dep=['p8_check_m581_m' if label in 'ab' else 'p8_check_m29_m']
        if m['split']:dep+=['p8_ipf_J']
        for l in (0,1):
            name=prefix+str(l)
            dx=m['dx'];cells=(2*m['x_half_um']/dx+1)*(2*m['y_half_um']/dx+1)
            job=native(name,single_deck(m,bool(l)),orig_bases(),dict(**m,pair=bool(l),variant=variant),
                 COMMON+['monitor_step_size='+str(m['dz'])],p+i*.0001+l*.00001,ram=round(78+cells*.00032),deps=dep)
            digest=jread(JOBS/name/'experiment.json')['command_digest']
            assert digest not in ids,(name,digest)
            ids.add(digest);jobs.append(job)
            ledger.append(dict(id=job['id'],variant=variant,label=label,pair=l,digest=digest,**m))
        post=after('pair_'+prefix,['p8_pair.py',prefix],['paired.json','trace.csv.gz'],18.02,[j['id'] for j in jobs[-2:]],ram=230)
        jobs.append(post)
    # Validate the actual incoming and outgoing arcs of the two-piece #54 junction.
    m=description('j');raw=single_deck(m,True);L=m['z_length_um']/2.
    for i,ratio in enumerate((-.55,-.3,.3,.55)):
        z=L*(1+ratio);aa=m['axes'][1] if ratio<0 else m['last_axis']
        trace=[dict(x_um=at(q,z)[0],tilt=at(q,z)[1],height_um=q['y']) for q in (m['axes'][0],aa)]
        args=[*COMMON,'index_profile=1',f'domain_min={z:.11f}',f'domain_max={z:.11f}','slice_display_mode=DISPLAY_CONTOURMAPXY',
             'grid_size=0.05','grid_size_y=0.05','boundary_min=-35','boundary_max=35','boundary_min_y=-7','boundary_max_y=7']
        jobs.append(native('idx_J'+str(i),raw,orig_bases(),dict(**m,requested_z_um=z,section=i,expected=trace),args,16.8+i*.001,ram=95,index=True))
    jobs.append(after('ipf_J',['p8_index.py','J'],['index.json'],16.81,[j['id'] for j in jobs[-4:]]))
    table('single_inputs.csv',ledger)
    emit('04_single',jobs)
if __name__=='__main__':release()

