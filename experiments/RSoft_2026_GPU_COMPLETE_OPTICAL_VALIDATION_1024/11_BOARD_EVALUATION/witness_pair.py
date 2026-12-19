"""Native BeamPROP validation on two independently ranked O2 neighbours. One contiguous local window per pair."""
from board_base import *
from target_pairs import packaged
from sections import clip
from angular_geometry import Curve,Piece,dot
from mixed530 import bounds,envelope,source_deck,write_once,verify,read_monitor,coeff
from beam import exact_source,make,block,BFILES,BASIS
from postbeam import project,read_field
from paired_control import surface
import numpy as np
import re
from numpy.linalg import norm
GEO=JOB/'witness_geometry'
RANK=JOB/'near28_O2/complex_states.npz'
SETTINGS={'C':(.35,1.,24.5,0,12.5),'M':(.25,1.,24.,0,12.5),'WA':(.25,1.,24.,2,12.5),
          'W':(.25,1.,30.,0,12.5),'F':(.25,.5,24.,0,6.25),'H':(.25,1.,24.,0,6.25),'U':(.20,1.,24.,0,12.5)}
TARGETS={329:(185,2,-1800.,8850.),406:(201,8,500.,7600.)}
def name(src,tier,part):return f'wit{src}_{tier}_{part}'
def folder(src,tier,part):return JOB/name(src,tier,part)
def getcoords(info):
    a=info['a'];b=info['b']
    return Curve(a,info['src_ids']),Curve(b,info['rx_ids'])
def mapped(src,rx,s):
    p,x,y,t,kx,ky=src.at(s)
    plane=rx.blocks[0];assert plane.k==0.
    denom=dot(t,plane.t)
    assert min(denom)>.965
    at=plane.s0+dot(p-plane.p,t)/denom
    q,u,v,T,*_=rx.at(at)
    assert min(at)>=plane.s0 and max(at)<=plane.s1
    shift=q-p
    assert np.max(abs(dot(shift,t)))<1.e-7
    dx,dy=dot(shift,x),dot(shift,y)
    measure=1.-kx*dx-ky*dy
    assert min(measure)>.98 and max(measure)<1.02
    angle=np.rad2deg(np.arccos(np.clip(dot(t,T),-1.,1.)))
    twist=np.rad2deg(np.arctan2(dot(x,v),dot(x,u)))
    return np.column_stack([dx,dy,s,at,measure,angle,twist])
def geometry():
    routes=load('O2');raw=[]
    with np.load(RANK)as z:
        for source,(receiver,rx_id,start,L)in TARGETS.items():
            a=packaged(routes[source-1]);b=packaged(routes[receiver-1])
            assert z['route_signatures'][source-1]==a['route_sha256'] and z['route_signatures'][receiver-1]==b['route_sha256']
            src_ids=[4,5,6];rx_ids=[rx_id]
            assert a['analytic'][5]['kind']=='line3' and b['analytic'][rx_id]['kind']=='line3'
            s0=a['analytic'][5]['s0_mm']*1000.+start;s1=s0+L
            rec=dict(source=source,receiver=receiver,board='O2',a=a,b=b,src_ids=src_ids,rx_ids=rx_ids,
                src_sha=a['route_sha256'],rx_sha=b['route_sha256'],s0_um=s0,s1_um=s1,L=L)
            src,rx=getcoords(rec)
            i=np.flatnonzero((z['source']==source)&(z['receiver']==receiver)).item()
            sref=float(z['station_um'][i]);tref=float(z['station_um'][z['reverse_index0'][i]])
            probe=mapped(src,rx,np.array([sref]))[0]
            assert abs(norm(probe[:2])-z['gap_um'][i])<.0001
            assert abs(probe[5]-z['angle_deg'][i])<1.e-6 and abs(probe[3]-tref)<.02
            seq=clip(a,s0*.001,s1*.001)
            lead=[[100.,0.,0.]]+clip(a,0.,s0*.001)
            assert abs(sum(t[0]for t in seq)-L)<1.e-6 and abs(sum(t[0]for t in lead)-100.-s0)<1.e-6
            knots=np.r_[0.,np.cumsum([p[0]for p in seq])]
            knots[-1]=L
            rec.update(sref_um=sref,tref_um=tref,gap_um=float(z['gap_um'][i]),angle_deg=float(z['angle_deg'][i]),
                       odd_anchor=float(z['frozen_fraction'][i]),sequence=seq,lead=lead,knots_um=knots.tolist())
            traces=mapped(src,rx,s0+np.linspace(0.,L,round(L/2.)+1))
            assert np.min(np.diff(traces[:,3]))>0
            inds=np.flatnonzero(np.diff(np.signbit(traces[:,0])))
            assert len(inds)==2,(source,inds)
            width=np.linalg.norm(traces[:,:2],axis=1)
            assert min(width[0],width[-1])>100.,(source,width[0],width[-1])
            raw.append(dict(board='O2',source=source,receiver=receiver,source_hash=rec['src_sha'],receiver_hash=rec['rx_sha'],
                 source_start_um=s0,source_end_um=s1,receiver_start_um=traces[0,3],receiver_end_um=traces[-1,3],
                 source_prefix_um=s0,active_length_um=L,angle_deg=rec['angle_deg'],nominal_min_gap_um=rec['gap_um'],
                 projected_crossings=len(inds),projected_crossing_s_um=traces[inds,2].tolist(),
                 edge_gap0_um=width[0],edge_gap1_um=width[-1],min_x_um=min(traces[:,0]),max_x_um=max(traces[:,0]),
                 max_abs_twist_deg=max(abs(traces[:,6])),maximum_angle_deg=max(traces[:,5]),minimum_angle_deg=min(traces[:,5]),
                 ranking_context='local odd fraction' if source==329 else 'launch and optimistic readout',absolute_valid=False))
            rec.update(rx_start_um=traces[0,3],rx_end_um=traces[-1,3])
            print(source,raw[-1],flush=True)
            jwrite(f'pair{source}.json',rec)
            cwrite(f'profile{source}.csv',[dict(zip(('dx_um','dy_um','source_s_um','receiver_s_um','metric','angle_deg','twist_deg'),row)) for row in traces])
    cwrite('geometry.csv',raw);cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'target_pairs.py',
           HERE/'angular_geometry.py',HERE/'sections.py',RANK,BOARDS['O2']]))
    jwrite('checks.json',dict(pairs=len(raw),source='reconstructed route files, both endpoints beyond 100 um central distance',
        transverse_basis='transported source X, Y and tangent right-handed; passive plane intersection exact on straight',
        retained='two projection crossings on each target, including intervening closer primitive contacts',
        direction='both actual input to other nominal forward direction, local sample only',absolute_valid=False))
def chords(record,step):
    src,rx=getcoords(record);s=record['s0_um'];nodes=[0.]
    for low,high in zip(record['knots_um'],record['knots_um'][1:]):
        m=max(1,math.ceil((high-low)/step-1.e-8))
        nodes.extend(np.linspace(low,high,m+1)[1:])
    nodes=np.array(nodes);n=s+nodes
    vals=mapped(src,rx,n);vals[:,2]=nodes
    center=mapped(src,rx,.5*(n[1:]+n[:-1]))
    drift=norm(.5*(vals[1:,:2]+vals[:-1,:2])-center[:,:2],axis=1)
    assert drift.max()<.004
    assert np.all(np.diff(vals[:,3])>0.) and np.max(abs(vals[:,6]))<1.e-4
    return vals,center,float(drift.max())
def build(rec,tier):
    h,dz,pad,order,step=SETTINGS[tier]
    P,mid,error=chords(rec,step)
    # Chord widths are projected using the active Cartesian metric at each midpoint.
    extent=math.ceil(np.max(abs(P[:,:2]))+pad+6.)
    limits={}
    for k,suffix in enumerate(['','_y']):
        limits['boundary_min'+suffix]=math.floor((min(0.,min(P[:,k]))-pad)/h)*h
        limits['boundary_max'+suffix]=math.ceil((max(0.,max(P[:,k]))+pad)/h)*h
    def primary(seq,ds):
        code=exact_source(make(seq,dx=h,dz=ds,pad=extent,lead=0.,order=order))
        code=code.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
        return envelope(code,limits)
    lead=rec['lead'];pL=sum(v[0]for v in lead);prefix_step=pL/round(pL/dz)
    before=primary(lead,prefix_step)
    base=primary(rec['sequence'],dz).decode().replace('launch_file = basis0.dat','launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    gradient=re.findall(r'(?ms)^segment \d+\n.*?^end segment\n',base)[1:]
    assert len(gradient)==sum(math.hypot(x,y)>1.e-13 for L,x,y in rec['sequence'])
    for g in gradient:
        assert 'COMBINE_ADD' in g and 'PROF_USER_' in g
        base=base.replace(g,'')
    extra=[];active=[]
    for j,(p,q,ref)in enumerate(zip(P,P[1:],mid),2):
        a={end+'.'+key:round(float(z),11)for end,v in [('begin',p),('end',q)]for key,z in zip('xyz',v)}
        slope=(q[:2]-p[:2])/(q[2]-p[2])/ref[4]
        for key,v in zip(('width','height'),slope):a['begin.'+key]=a['end.'+key]=7.*np.sqrt(1.+v*v)
        active.append('\n'+block('segment '+str(j),a))
        extra.append('\n'+block('segment '+str(j),dict(**a,profile_type='PROF_INACTIVE')))
    common=''
    for j,g in enumerate(gradient,len(P)+1):
        common+='\n'+re.sub(r'^segment \d+\n','segment '+str(j)+'\n',g)
    common+='pathway 2\n'+''.join('\t'+str(j)+'\n'for j in range(2,len(P)+1))+'end pathway\n'
    for i,label in [(8,'MONITOR_FILE_POWER'),(11,'MONITOR_FILE_PHASE')]:
        for j,f in enumerate(BFILES):
            common+=block('monitor '+str(i+j),dict(pathway=2,monitor_type=label,monitor_file=f,monitor_tilt=1))
    live=(base+''.join(active)+common).encode('ascii')
    blank=(base+''.join(extra)+common).encode('ascii')
    assert live==blank.replace(b'\tprofile_type = PROF_INACTIVE\n',b'')
    assert bounds(live)==bounds(before) and len(gradient)>0
    mid_z=rec['L']/2.
    source,rx=getcoords(rec)
    test=mapped(source,rx,np.array([rec['s0_um']+mid_z]))[0]
    *_,kx,ky=source.at(np.array([rec['s0_um']+mid_z]))
    meta={k:rec[k]for k in ('board','source','receiver','src_sha','rx_sha','s0_um','s1_um','L','sref_um','tref_um','gap_um','angle_deg','odd_anchor','knots_um','sequence','lead','rx_start_um','rx_end_um')}
    meta.update(tier=tier,x_um=h,dz_um=dz,pad_um=pad,pade=order,geometry_step_um=step,chords=len(P)-1,max_chord_deviation_um=error,
       points=P.tolist(),window=limits,mid_z_um=mid_z,mid_xy=test[:2].tolist(),mid_kx=float(kx[0]),mid_ky=float(ky[0]),
       source_length_um=pL,prefix_step_um=prefix_step,calculated_start_angle_deg=float(P[0,5]),calculated_end_angle_deg=float(P[-1,5]),
       native_entry='full .fld from centered isolated source. matched rectangular window.',nominal_absolute_valid=False,
       live_sha=sha(live),blank_sha=sha(blank),src_sha_deck=sha(before),geometry_sha=sha(GEO/f"pair{rec['source']}.json"))
    return meta,before,live,blank
def prepare(batch,tiers):
    jobs=[]
    for tier,pri in tiers:
        for source in TARGETS:
            rec=jread(GEO/f'pair{source}.json')
            meta,before,live,blank=build(rec,tier)
            keys=['src','join','live','blank','idx_live','idx_blank','summary']
            dd={k:folder(source,tier,k)for k in keys}
            for key,d in dd.items():
                d.mkdir(parents=True,exist_ok=True)
                if (d/'meta.json').exists():assert jread(d/'meta.json')==meta
                else:jwrite(d/'meta.json',meta)
                if key in ('join','summary'):continue
                for f in BFILES:write_once(d/f,(BASIS/f).read_bytes())
                write_once(d/'design.ind',before if key=='src' else blank if 'blank'in key else live)
            cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
            def native(k,dep,args,expects,prio):
                jobs.append((dd[k].name,'',[],expects,dict(lane='cpu',cmd=cmd+args,group='board_witness_bpm',limit=1,
                  priority=prio,threads=1,ram=320,timeout=36000,deps=['board_'+dd[x].name for x in dep]+['board_witness_geometry'])))
            q=pri+.001*(source==406)
            native('src',[],[f"monitor_step_size={meta['prefix_step_um']}"],['out.fld','out.mon'],q)
            jobs.append((dd['join'].name,'witness_pair.py',['join',str(source),tier],['input.csv','checks.json','sources.csv'],
                      dict(priority=7.52,lane='post',ram=560,deps=['board_'+dd['src'].name])))
            for side in ('live','blank'):
                z=meta['mid_z_um'];key='idx_'+side
                native(key,['join'],['index_profile=1',f'domain_min={z}',f'domain_max={z}','slice_display_mode=DISPLAY_CONTOURMAPXY'],['out.ipf'],q-.06)
                native(side,['join',key],[f"monitor_step_size={meta['dz_um']}"],['out.fld','out.mon'],q-.04)
            jobs.append((dd['summary'].name,'witness_observe.py',[str(source),tier],['pair.csv','profiles.npz','endpoints.csv','checks.json'],
                dict(priority=8.3,lane='post',ram=740,deps=['board_'+dd[k].name for k in ('live','blank','idx_live','idx_blank')])))
            print(source,tier,meta['chords'],meta['window'],meta['max_chord_deviation_um'])
    print(feed(batch,jobs))
def join(src,tier):
    d=folder(src,tier,'src');verify(d,['out.fld','out.mon'])
    meta=jread(d/'meta.json')
    assert sha(d/'design.ind')==meta['src_sha_deck']
    m=read_monitor(d/'out.mon',8)
    x,y,w,z=read_field(d/'out.fld');h=meta['x_um']
    assert abs(z-meta['source_length_um'])<.01 and abs(z-m[-1,0])<.1
    assert np.min(m[:,1])>.3 and .94<m[0,1]<1.01 and np.iscomplexobj(w)
    q0=norm(surface(x,y)[0])**2*h*h
    q=norm(w)**2*h*h;delta=db(q/q0/m[-1,2]);assert abs(delta)<.005
    rec=project(d/'out.fld')
    g=m[-1,[1,3,4]].sum()
    assert abs(db(rec['file_guided']/q0/g))<.005
    s=sha(d/'out.fld');p=m[-1]
    for key in ('live','blank','idx_live','idx_blank'):
        target=folder(src,tier,key)
        assert jread(target/'meta.json')==meta
        write_once(target/'incident.fld',(d/'out.fld').read_bytes())
        assert sha(target/'incident.fld')==s
    row=dict(source=src,receiver=meta['receiver'],tier=tier,prefix_s_um=meta['s0_um'],source_input_guided=m[0,[1,3,4]].sum(),
         prefix_file_um=z,launch_mesh_power=q0,window_file=q,window_monitor=p[2],restored_minus_monitor_db=delta,
         guided=g,odd_fraction=p[[3,4]].sum()/g,source_fund=p[1],source_odd_X=p[3],source_odd_Y=p[4],
         X_phase_deg=p[6]-p[5],Y_phase_deg=p[7]-p[5],input_sha=s,**rec)
    cwrite('input.csv',[row]);cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'paired_control.py',
        d/'task.json',d/'design.ind',d/'out.mon',d/'out.fld',d/'meta.json',GEO/f'pair{src}.json']))
    jwrite('checks.json',dict(source=src,tier=tier,launch_copies=4,identical=True,unmodified=True,normalized_window_delta_db=delta))
if __name__=='__main__':
    if sys.argv[1]=='geometry':geometry()
    if sys.argv[1]=='join':join(int(sys.argv[2]),sys.argv[3])
