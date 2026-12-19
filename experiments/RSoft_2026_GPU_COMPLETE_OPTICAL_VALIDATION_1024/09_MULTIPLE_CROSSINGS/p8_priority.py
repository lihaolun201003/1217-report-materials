"""Extend P8 to historical maxima and the actual 90 degree straight-straight corridor.
No solver invocation. Publish immutable queue entries only with --register.
"""
from p8_single import *
EXTRA={'k':('G4',778,744),'n':('G4',423,437),'r':('G4',586,976),'u':('G4',720,669)}
NATIVE_90=('G4',576,699)
def selected_metrics():
    a=cread(ROOT/'directed_events_5098.csv.gz')
    selected={v:k for k,v in {**CANDIDATES,**EXTRA,'v':NATIVE_90}.items()}
    result=[]
    for scope in ('fund','guided'):
        for kind in ('MF','MW','FU','adopted_delta'):
            k='old_'+scope+'_'+kind+'_db'
            group=sorted((r for r in a if r[k]),key=lambda r:-abs(float(r[k])))
            rank=0;prev=None
            for i,r in enumerate(group):
                val=abs(float(r[k]))
                if prev is None or abs(val-prev)>1.e-9:rank=i+1
                key=r['board'],int(r['event']),int(r['source'])
                if rank<=8 or key in selected:
                    result.append(dict(scope=scope,contrast=kind,rank_abs=rank,matched_count=len(group),rank_tie_tolerance_db=1e-9,
                           historical_change_db=float(r[k]),case_name=r['case_name'],geometry=r['shape'],
                           selected_label=selected.get(key,''),planned_mechanism='single_pair' if key in selected else '',
                           key=r['paired_location_key']))
                prev=val
    table('priority_metric_ranks.csv',result)
    ll=[r for r in a if r['shape']=='line_line']
    assert len(ll)==370 and all(abs(float(r['folded_deg']))==90 for r in ll)
    return [r for r in a if (r['board'],int(r['event']),int(r['source'])) in selected]
def right_angle(dx=.25,dz=.35,height=0.,pad=0.):
    r=events()[NATIVE_90]
    assert r['shape']=='line_line' and abs(float(r['folded_deg']))==90
    assert all(float(r[k])==0 for k in ('k1_before','k1_after','k2_before','k2_after'))
    assert min(float(r[k])for k in ('primary_before_um','primary_after_um','other_before_um','other_after_um'))>100.
    length=140.;xhalf=51.+pad
    return dict(family='single',board='G4',event=576,incident=699,neighbor=int(r['neighbor']),aliases=[],
        local_angle_deg=float(r['folded_deg']),alignment=int(r['alignment']),z_length_um=length,
        axes=[axis(0.,length/2,0.,0.,-height/2)],last_axis=None,
        terminal_separation_um=[length/2,length/2],dx=dx,dz=dz,span=length/2,tangent=False,height_um=height,
        offset_um=0.,x_half_um=xhalf,y_half_um=25.+height/2+pad,pade=2,boundary='BC_STBC',pml_um=None,
        split=True,shape='line_line',launch_file='basis0.dat',mode=0,geometry_reference_sha256=uid(r),
        physical=height==0.,reported_neighbor='No z-normal secondary monitor at 90 degrees',
        transverse_rect=dict(width=2*xhalf+4.,height=7.,zmin=length/2-3.5,zmax=length/2+3.5,y=height/2))
def right_deck(m,live):
    source=deck(m,[],False);q=m['transverse_rect']
    # The 90-degree uniform straight guide occupies all x across the computational
    # box for exactly seven micrometres of axial length. No 1/cos(90) projection.
    rect=['segment 2']
    for a,z in [('begin',q['zmin']),('end',q['zmax'])]:
        rect.extend([f'\t{a}.x = 0',f"\t{a}.y = {q['y']:.12f}",f'\t{a}.z = {z:.12f}',f"\t{a}.width = {q['width']:.12f}"])
    if not live:rect.append('\tprofile_type = PROF_INACTIVE')
    rect+=['end segment','','monitor 1\n']
    assert source.count('monitor 1\n')==1
    return source.replace('monitor 1\n','\n'.join(rect))
def register():
    a=selected_metrics();table('additional_priority_events.csv',a)
    CANDIDATES.update(EXTRA)
    cases=[];jobs=[];inputs=[]
    for label in EXTRA:
        for v,dx,dz in [('m',.25,.35),('f',.175,.175)]:
            for tg in (False,True):
                tag=('s'if v=='m'else 'sf')if tg else v
                cases.append((label,tag,description(label,dx=dx,dz=dz,tangent=tg)))
    for v,dx,dz,height,pad in [('m',.25,.35,0,0),('t',.25,.175,0,0),('f',.175,.175,0,0),('w',.25,.35,0,10),
           ('y10',.25,.35,10,0),('z10',.175,.175,10,0),('y50',.25,.35,50,0),('z50',.175,.175,50,0)]:
        cases.append(('v',v,right_angle(dx,dz,float(height),float(pad))))
    pool={}
    for p in JOBS.glob('*/experiment.json'):
        d=jread(p).get('command_digest')
        if d:pool[d]=p.parent.name
    witness=right_angle(height=10.);draw=right_deck(witness,True)
    for i,dfr in enumerate((-3.65,-3.35,3.35,3.65)):
        z=witness['z_length_um']/2+dfr
        args=[*COMMON,'index_profile=1',f'domain_min={z:.12f}',f'domain_max={z:.12f}','slice_display_mode=DISPLAY_CONTOURMAPXY',
          'grid_size=0.05','grid_size_y=0.05','boundary_min=-10','boundary_max=10','boundary_min_y=-11','boundary_max_y=11']
        jobs.append(native('idx_Q'+str(i),draw,orig_bases(),dict(**witness,requested_z_um=z,secondary_active=abs(dfr)<3.5),
                          args,20.31+i*.001,ram=90,index=True))
    jobs.append(after('ipf_Q',['p8_priority_check.py'],['index.json'],20.33,[j['id']for j in jobs]))
    for i,(label,tag,m) in enumerate(cases):
        prefix='s'+label+'_'+tag
        dep=['p8_ipf_Q']if label=='v' else ['p8_check_m581_m']
        for arm in (0,1):
            name=prefix+str(arm)
            binary=right_deck(m,bool(arm)) if label=='v'else single_deck(m,bool(arm))
            cells=(2*m['x_half_um']/m['dx']+1)*(2*m['y_half_um']/m['dx']+1)
            args=[*COMMON,'monitor_step_size='+str(m['dz'])]
            job=native(name,binary,orig_bases(),dict(**m,pair=bool(arm),variant=tag),args,
                 23.6+i*.001+arm*.0001,ram=round(86+cells*.00037),deps=dep)
            digest=jread(JOBS/name/'experiment.json')['command_digest']
            assert pool.get(digest,name)==name,(name,pool.get(digest))
            pool[digest]=name;jobs.append(job)
            inputs.append(dict(id=job['id'],variant=tag,label=label,pair=arm,digest=digest,**m))
        jobs.append(after('pair_'+prefix,['p8_pair.py',prefix],['paired.json','trace.csv.gz'],20.34,
                  [j['id']for j in jobs[-2:]],ram=230))
    assert len(jobs)==77 and len(inputs)==48
    table('single_priorities.csv',inputs)
    if '--register'in sys.argv:emit('11_priorities',jobs)
    print('checked',Counter(j['lane']for j in jobs))
if __name__=='__main__':register()
