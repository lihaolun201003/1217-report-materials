"""RSoft 2026. Complete complex isolated 312 prefix restarted into paired true active/blank 5.75 mm tests."""
from board_base import *
from beam import make,exact_source,block,BFILES,BASIS
from postbeam import read_field,project,ortho_projector
from sections import clip
from angular_geometry import Piece
import numpy as np
import re
import shutil
from collections import defaultdict
from scipy.interpolate import RegularGridInterpolator
ARCH=NEW/'05_REAL_3D_PROXIMITY/exposure_checks'
ROUTES=JOB/'targets/routes_analytic.json'
TOP=JOB/'targets/directed_14.csv'
CASES={'C':('C',.35,1.,24.5,False,10.1),'M':('M',.25,1.,24.,False,10.2),
       'F':('F',.25,.5,24.,False,13.1),'W':('pad',.25,1.,30.,False,13.2),
       'U':('U',.20,1.,24.,False,14.2),'Mcompact':('M',.25,1.,24.,True,14.6)}
NUM=3
def folders(t):
    return {k:JOB/('mix312_'+t+'_'+k) for k in ('src','join','idx_live','idx_blank','live','blank','summary')}
def write_once(p,b):
    if p.is_file():assert p.read_bytes()==b,p
    else:
        tmp=p.with_suffix('.part')
        tmp.write_bytes(b);os.replace(tmp,p)
def exact_geometry():
    allroutes=jread(ROUTES)['Z1778'];s=allroutes['312'];r=allroutes['324']
    x,=[t for t in cread(TOP) if t['source']=='312' and t['receiver']=='324' and t['board']=='Z1778']
    assert s['route_sha256']==x['source_hash'] and r['route_sha256']==x['receiver_hash']
    src=Piece(s['analytic'][5]);dst=Piece(r['analytic'][5])
    assert src.k==dst.k==0.
    z=np.array([0.,5750.])
    event,=[row for row in cread(JOB/'sections/events.csv') if row['board']=='Z1778' and row['source']=='312' and row['receiver']=='324']
    assert event['source_hash']==s['route_sha256'] and event['receiver_hash']==r['route_sha256']
    lead_s=float(event['source_entry_mm'])*1000.
    assert abs(float(event['length_um'])-5750.)<1e-7 and abs(lead_s-src.s0-1000.)<1e-5
    P,X,Y,T,*_=src.at(lead_s+z)
    cosine=src.t@dst.t
    q=dst.s0+(P-dst.p)@src.t/cosine
    R,*_=dst.at(q)
    d=R-P
    assert np.max(abs(d@src.t))<1.e-6
    p=np.column_stack([d@src.x,d@src.y,z,q*.001,np.ones(len(z))])
    record=jread(ARCH/'bpm_test_312_M_live/original.json')['geometry']
    assert np.allclose(p,record['points'],atol=1.e-7,rtol=0.),(p,record)
    assert abs(record['entry_mm']-lead_s*.001)<1.e-8
    assert abs(float(record['heading_difference_deg'])-np.degrees(np.arccos(cosine)))<1.e-6
    before=[[100.,0.,0.]]+clip(s,0.,record['entry_mm'])
    assert abs(sum(t[0] for t in before)-100.-lead_s)<1e-5
    return s,r,x,record,before
def bounds(deck):
    fields={}
    for k in ('boundary_min','boundary_max','boundary_min_y','boundary_max_y'):
        match=re.findall('^'+k+r' = (.+)$',deck.decode(),re.M)
        assert len(match)==1
        fields[k]=float(match[0])
    return fields
def envelope(deck,limits):
    text=deck.decode()
    for k,v in limits.items():
        text,n=re.subn('^'+k+r' = .+$',k+' = '+str(v),text,flags=re.M)
        assert n==1
    return text.encode()
def local_deck(record,t,live):
    key,h,dz,pad,compact,priority=CASES[t]
    side='live' if live else 'blank'
    old=ARCH/f'bpm_test_312_{key}_{side}'
    if (old/'design.ind').exists():
        info=jread(old/'original.json')
        assert info['active']==live and info['geometry']==record and np.allclose(info['mesh'],[h,dz,pad])
        raw=(old/'design.ind').read_bytes()
        assert sha(raw)==info['history']['design_sha256']
    else:
        from xt_turns import deck
        raw=deck(record,h,dz,pad,0,live).replace(b'launch_file = basis0.dat',b'launch_file = incident.dat')
    assert raw.count(b'launch_file = incident.dat')==1
    code=raw.replace(b'launch_file = incident.dat',b'launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    for j in range(3):
        code+=block('monitor '+str(j+11),dict(pathway=2,monitor_type='MONITOR_FILE_PHASE',monitor_file=BFILES[j],monitor_tilt=1)).encode()
    return code,raw
def source_deck(lead,t,box):
    key,h,dz,pad,compact,priority=CASES[t]
    L=sum(q[0] for q in lead)
    ds=L/round(L/dz)
    extent=pad if compact else math.ceil(max(abs(v) for v in box.values())+5)
    source=exact_source(make(lead,dx=h,dz=ds,pad=extent,lead=0.,order=0))
    source=source.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    if not compact:source=envelope(source,box)
    return source,ds
def prepare(group,tiers):
    s,r,nearest,record,lead=exact_geometry()
    plan=[]
    cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
    for t in tiers:
        key,h,dz,pad,compact,priority=CASES[t]
        priority+=3.45
        dd=folders(t)
        for d in dd.values():d.mkdir(exist_ok=True,parents=True)
        active,raw_active=local_deck(record,t,True)
        blank,raw_blank=local_deck(record,t,False)
        assert active==blank.replace(b'\tprofile_type = PROF_INACTIVE\n',b'')
        assert bounds(active)==bounds(blank)
        prefix,ds=source_deck(lead,t,bounds(active))
        c=dict(board='Z1778',source=312,receiver=324,tier=t,old_tier=key,window_type='compact_source' if compact else 'matched_window',
             launch='BPM full complex output of real isolated transported prefix',lead_um=100.,
             x_um=h,local_dz_um=dz,nominal_pad_um=pad,prefix_dz_um=ds,prefix_length_um=sum(x[0] for x in lead),
             prefix_profile=lead,profile_sha=uid(lead),src_window=bounds(prefix),local_window=bounds(active),
             real_geometry={k:record[k] for k in ('board','source','receiver','L','points','entry_mm','exit_mm','heading_difference_deg','transverse_cross_dot')},
             source_sha=s['route_sha256'],receiver_sha=r['route_sha256'],source_record_sha=sha(ROUTES),
             exact_closest_s_mm=float(nearest['source_s0_mm']),closest_gap_um=float(nearest['gap_um']),
             entry_minus_closest_um=(record['entry_mm']-float(nearest['source_s0_mm']))*1.e3,
             prior_live_design_sha=sha(raw_active),prior_blank_design_sha=sha(raw_blank),tools=['RSoft 2026','BeamPROP'],
             prefix_design_sha=sha(prefix),live_design_sha=sha(active),blank_design_sha=sha(blank),
             basis_sha={name:sha(BASIS/name) for name in BFILES},unit='um',full_route=False,nominal_absolute_valid=False)
        for k,d in dd.items():
            meta=d/'meta.json'
            if meta.exists():assert jread(meta)==c
            else:jwrite(meta,c)
            if k in ('join','summary'):continue
            for name in BFILES:write_once(d/name,(BASIS/name).read_bytes())
            content=prefix if k=='src' else blank if 'blank' in k else active
            write_once(d/'design.ind',content)
        def native(which,params,expects,dep,prio):
            plan.append((dd[which].name,'',[],expects,dict(lane='cpu',cmd=cmd+params,group='native_mixed530',
               limit=2,priority=prio,threads=1,ram=210,timeout=28800,deps=['board_'+dd[q].name for q in dep])))
        native('src',[f'monitor_step_size={ds}'],['out.fld','out.mon'],[],priority)
        plan.append((dd['join'].name,'mixed312.py',['join',t],['join.json','evidence.csv','sources.csv'],
                   dict(lane='post',priority=6.7,ram=365,deps=['board_'+dd['src'].name])))
        for side in ('live','blank'):
            idx='idx_'+side
            native(idx,['index_profile=1','domain_min=2875.0','domain_max=2875.0','slice_display_mode=DISPLAY_CONTOURMAPXY'],['out.ipf'],['join'],priority-.32)
            native(side,[f'monitor_step_size={dz}'],['out.fld','out.mon'],['join',idx],priority-.21)
        plan.append((dd['summary'].name,'mixed312.py',['reduce',t],['summary.csv','seams.csv','traces.npz','checks.json','sources.csv'],
                  dict(priority=7.2,lane='post',ram=510,deps=['board_'+dd[q].name for q in ('live','blank','idx_live','idx_blank')])) )
    print(feed(group,plan))
def verify(d,outputs):
    task=jread(d/'task.json')
    assert task['state']=='COMPLETED' and task['rc']==0
    for name in outputs:
        assert task['outputs'][name]==sha(d/name)
    if (d/'design.ind').exists():
        assert task['inputs']['design.ind']==sha(d/'design.ind')
        for a in BFILES:
            assert sha(d/a)==sha(BASIS/a)==task['inputs'][a]
    return task
def coeff(row):
    return np.sqrt(np.maximum(row[[1,3,4]],0.)/row[2])*np.exp(1j*np.deg2rad(row[5:8]-row[5]))
def read_monitor(p,columns):
    a=np.loadtxt(p,skiprows=5)
    assert a.shape[1]==columns and np.all(np.isfinite(a)) and np.all(np.diff(a[:,0])>0)
    assert np.min(a[:,[1,2,3,4]])>=0.
    if columns>8:assert np.min(a[:,8:11])>=0.
    return a
def join(t):
    d=folders(t);src=d['src'];q=jread('meta.json')
    verify(src,['out.mon','out.fld'])
    assert sha(src/'design.ind')==q['prefix_design_sha']
    z=read_monitor(src/'out.mon',8)
    x,y,w,L=read_field(src/'out.fld')
    assert np.iscomplexobj(w) and np.isfinite(w).all()
    assert max(abs(L-q['prefix_length_um']),abs(z[-1,0]-q['prefix_length_um']))<.1,(L,z[-1,0],q['prefix_length_um'])
    lim=q['src_window']
    assert max(abs(v-lim[k]) for v,k in zip((x[0],x[-1],y[0],y[-1]),('boundary_min','boundary_max','boundary_min_y','boundary_max_y')))<.001
    assert .95<z[0,1]<=1.001 and z[0,[3,4]].sum()<1.e-5
    m=project(src/'out.fld');p=z[-1,[1,3,4]]
    assert max(abs(m['file_guided']-p.sum()),abs(m['file_window']-z[-1,2]))<.005
    evidence=dict(tier=t,entry_grid_x=len(x),entry_grid_y=len(y),guided_launch=z[0,[1,3,4]].sum(),window_launch=z[0,2],
        output_s_um=z[-1,0],expected_s_um=q['prefix_length_um'],fund=p[0],oddX=p[1],oddY=p[2],
        guided=p.sum(),window=z[-1,2],odd_fraction=p[1:].sum()/p.sum(),x_relative_phase_deg=z[-1,6]-z[-1,5],
        y_relative_phase_deg=z[-1,7]-z[-1,5],max_total_power=z[:,2].max(),min_residual=np.min(z[:,2]-z[:,[1,3,4]].sum(axis=1)),
        sha_fld=sha(src/'out.fld'),sha_mon=sha(src/'out.mon'),**m)
    cwrite('evidence.csv',[evidence])
    paths=[Path(__file__),HERE/'board_base.py',SCRIPTS/'beam.py',SCRIPTS/'postbeam.py',src/'meta.json',src/'design.ind',
         src/'task.json',src/'out.fld',src/'out.mon',ROUTES,TOP,*(BASIS/name for name in BFILES)]
    for k in ('live','blank','idx_live','idx_blank'):
        assert jread(d[k]/'meta.json')==q
        write_once(d[k]/'incident.fld',(src/'out.fld').read_bytes())
        assert sha(d[k]/'incident.fld')==evidence['sha_fld']
    cwrite('sources.csv',manifest(paths))
    jwrite('join.json',dict(input='raw complex native field, unchanged',source_sha256=evidence['sha_fld'],
       output_copies=4,all_identical=True,nearfield_truncation=q['window_type'],no_modal_reset=True))
def modal_check(field,meta):
    x,y,w,z=read_field(field)
    h=meta['x_um'];P=vec0=np.array(meta['real_geometry']['points'])
    dx,dy=P[-1,:2];u,v=(P[1,:2]-P[0,:2])/P[1,2]
    X,Y=np.meshgrid(x-dx,y-dy)
    tilt=(X*u+Y*v)/math.sqrt(1+u*u+v*v)
    M,area,dev=ortho_projector(tuple(x-dx),tuple(y-dy))
    tg={}
    for sign,key in [(1,'positive'),(-1,'negative'),(0,'none')]:
        Q=w*np.exp(-1j*sign*2*np.pi*1.503/1.31*tilt)
        c=M@Q.ravel()
        tg['projection_'+key]=mag0(c)
    return dict(**tg,projection_gram_dev=dev,terminal_plane_um=z,field_total=mag0(w)*area)
def mag0(x):return float(np.linalg.norm(x)**2)
def reduce(t):
    dd=folders(t);q=jread('meta.json');c=q['real_geometry']
    src=dd['src'];files=[Path(__file__),HERE/'board_base.py',src/'task.json',src/'out.fld',src/'out.mon',
       dd['join']/'join.json',dd['join']/'evidence.csv',dd['join']/'sources.csv']
    prior=read_monitor(src/'out.mon',8)
    source_guided=prior[0,[1,3,4]].sum()
    pre_end=prior[-1,[1,3,4]].sum()
    records=[];matrices={};traces={};independent=[]
    for role in ('live','blank'):
        index=dd['idx_'+role];d=dd[role]
        verify(index,['out.ipf']);verify(d,['out.mon','out.fld'])
        for run in (index,d):
            assert sha(run/'incident.fld')==sha(src/'out.fld')
            assert sha(run/'design.ind')==q[role+'_design_sha']
            files.extend([run/'task.json',run/'design.ind',run/'meta.json'])
        files.extend([d/'out.fld',d/'out.mon',index/'out.ipf'])
        X,Y,I,Z=read_field(index/'out.ipf');mid=np.mean(np.array(c['points']),axis=0)
        n0=I[np.argmin(abs(Y)),np.argmin(abs(X))]
        n1=I[np.argmin(abs(Y-mid[1])),np.argmin(abs(X-mid[0]))]
        assert max(abs(n0-1.5065),abs(n1-(1.5065 if role=='live' else 1.5)))<2.e-5
        assert abs(Z-2875.)<.001
        m=read_monitor(d/'out.mon',14)
        assert abs(m[-1,0]-5750)<.05 and abs(m[0,0])<1.e-5
        scale=prior[-1,2]/m[0,2]
        guided=scale*m[0,[1,3,4]].sum()
        seam=abs(db(guided/pre_end))
        phase=np.max(abs(coeff(prior[-1])-coeff(m[0])))
        indep=modal_check(d/'out.fld',q)
        records.append(dict(tier=t,role=role,matched_input_sha=sha(d/'incident.fld'),source_index=n0,receiver_index=n1,
            z_um=Z,scale=scale,window0=m[0,2],guided0=guided,raw_prefix_guided=pre_end,
            norm_complex_seam=phase,abs_guided_seam_db=seam,seam_pass=phase<1.e-3 and seam<.005,
            power_increase=max(m[:,2]-m[0,2]),minimum_unassigned=np.min(m[:,2]-m[:,[1,3,4]].sum(axis=1)-m[:,8:11].sum(axis=1)),
            monitor_receiver_raw=m[-1,8:11].sum(),monitor_total=m[-1,2],file_total_residual=indep['field_total']-m[-1,2],**indep))
        matrices[role]=m
        traces[role+'_raw']=m
        traces[role+'_received']=scale*m[:,8:11]/source_guided
        traces[role+'_receiver_phasor']=np.sqrt(traces[role+'_received'])*np.exp(1j*np.deg2rad(m[:,11:14]))
        traces[role+'_window_total']=m[:,2]*scale/source_guided
    a=matrices['live'];b=matrices['blank'];assert np.array_equal(a[:,0],b[:,0])
    z=a[:,0];on=traces['live_received'];off=traces['blank_received']
    p=on.sum(axis=1);q0=off.sum(axis=1)
    diff=traces['live_receiver_phasor']-traces['blank_receiver_phasor']
    tail=z>=z[-1]-25
    floor=max(float(np.ptp(p[tail])),float(q0[tail].max()))
    peak=int(np.argmax(q0));signal=int(np.argmax(p))
    margin=db(p[-1]/floor) if floor>0 else None
    along=db(p[-1]/q0.max()) if q0.max()>0 else None
    qd=np.sum(abs(diff)**2,axis=1)
    probes=[]
    for t0 in (0,50,100,250,500,1000,2000,2875,4000,5000,5500,5650,5700,5750):
        j=int(np.argmin(abs(z-t0)))
        win=np.abs(z-z[j])<=25.0001
        quiet=max(np.ptp(p[win]),np.max(q0[win]))
        probes.append(dict(tier=t,z_um=z[j],active_power=p[j],blank_power=q0[j],noise_power=quiet,
             active_db=db(p[j]),blank_db=db(q0[j]),local_margin_db=db(p[j]/quiet) if quiet>0 else None,
             coherent_difference_db=db(qd[j]),receiver_fund_db=db(on[j,0]),receiver_oddX_db=db(on[j,1]),receiver_oddY_db=db(on[j,2])))
    paired=dict(tier=t,board='Z1778',source=312,receiver=324,s0_mm=c['entry_mm'],length_um=c['L'],
        x_um=q['x_um'],dz_um=q['local_dz_um'],pad_um=q['nominal_pad_um'],window_type=q['window_type'],
        incident_hash=sha(src/'out.fld'),guided_power_at_source=source_guided,source_prefix_guided=pre_end,
        entrance_odd_fraction=prior[-1,[3,4]].sum()/pre_end,seam_max_amp=max(x['norm_complex_seam'] for x in records),
        seam_max_db=max(x['abs_guided_seam_db'] for x in records),seam_pass=all(x['seam_pass'] for x in records),
        active_endpoint_db=db(p[-1]),blank_endpoint_db=db(q0[-1]),tail_floor_db=db(floor),local_margin_db=margin,
        active_over_local_incident_db=db(p[-1]*source_guided/pre_end),active_fund_db=db(on[-1,0]),
        active_oddX_db=db(on[-1,1]),active_oddY_db=db(on[-1,2]),peak_blank_db=db(q0[peak]),peak_blank_um=z[peak],
        peak_signal_db=db(p[signal]),peak_signal_um=z[signal],whole_blank_margin_db=along,
        diagnostic_subtracted_phasor_db=db(qd[-1]),passes_local_floor=bool(margin is not None and margin>=10.),
        passes_whole_background=bool(along is not None and along>=10.),nominal_output_valid=False,nominal_output_db=None)
    cwrite('summary.csv',[paired]);cwrite('probes.csv',probes);cwrite('seams.csv',records)
    traces.update(z_um=z,phase_difference=diff,uncorrected_fundamental_launch=source_guided,full_prefix_monitor=prior)
    np.savez_compressed('traces.npz',**traces);cwrite('sources.csv',manifest(files))
    status='PARTIALLY_VALIDATED' if paired['seam_pass'] and paired['passes_local_floor'] and paired['passes_whole_background'] else 'UNRESOLVED'
    jwrite('checks.json',dict(tier=t,normalization='RSoft receiver 3 guided modes divided by initial guided power of the full prefix',
        active_and_blank_identical_input=True,window_affects_branch=True,local_status=status,physical_pair_status='UNRESOLVED',
        restrictions='5.75 mm real subsection, receiver before and after omitted, no other guide, no reflection, no claim from phasor subtraction'))
if __name__=='__main__':
    action=sys.argv[1]
    if action=='prepare':prepare(sys.argv[2],sys.argv[3:])
    elif action=='join':join(sys.argv[2])
    elif action=='reduce':reduce(sys.argv[2])
    else:raise ValueError(action)
