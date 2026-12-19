"""Independent O2 straight-source, curved-receiver local controls with true isolated incoming and outgoing histories."""
from board_base import *
from trace_operator import get
from target_pairs import packaged
from angular_geometry import Curve,dot
from angle_history import propagate,Engine
from mixed530 import write_once,bounds,envelope
from paired_control import serialize,BASIS,BFILES,surface
from native_projection import readset
from flux_fields import Full,MODE,SEM,table
from beam import block,exact_source,make
from functools import lru_cache
import time,re,numpy as np
from numpy.linalg import norm
ROOT=JOB/'arc_geometry'
SITES={169:(365,[2],[4]),124:(122,[5],[5,6])}
MESHS={'C':(.35,1.,28.,12.5,0),'M':(.25,1.,28.,12.5,0),'W':(.25,1.,35.,12.5,0),
       'H':(.25,1.,28.,6.25,0),'F':(.25,.5,28.,6.25,0),'U':(.20,.5,28.,6.25,0),'P':(.25,1.,28.,12.5,2)}
def ident(src,tier,stage):return f'arc{src}_{tier}_{stage}'
def taskdir(src,tier,stage):return JOB/ident(src,tier,stage)
def data(src):return jread(ROOT/f'pair{src}.json')
def curves(rec):return Curve(rec['a'],rec['ia']),Curve(rec['b'],rec['ib'])
def intersection(rec,S):
    left,right=curves(rec)
    p,x,y,t,*_=left.at(S)
    h=rec['t_ref_um']+S-rec['s_ref_um']
    assert h.min()>right.start and h.max()<right.end,(min(h)-right.start,max(h)-right.end)
    for _ in range(7):
        q,u,v,T,*_=right.at(h)
        angle=dot(t,T);assert min(angle)>.94
        delta=dot(q-p,t)/angle
        if max(abs(delta))<1.e-8:break
        h-=delta
    assert max(abs(dot(t,q-p)))<1.e-6
    dx,dy=dot(q-p,x),dot(q-p,y)
    assert max(abs(dot(x,v)))<1.e-7 and max(abs(dot(y,u)))<1.e-7
    assert min(dot(x,u))>.94 and min(dot(v,y))>.999999
    return np.column_stack([dx,dy,S-rec['start_um'],h,np.rad2deg(np.arctan2(dot(T,x),angle)),angle,dot(T,x),dot(T,y)])
def sample(rec,step):
    # Break a receiver arc exactly at every primitive end that intersects the source-normal slab.
    lo=rec['start_um'];hi=rec['end_um'];cuts=[lo,hi]
    a,b=curves(rec);P,X,Y,T,*_=a.at(np.array([lo]))
    for m in b.cuts:
        q=b.at(np.array([m]))[0];s=lo+dot(q-P,T)[0]
        if lo<s<hi:cuts.append(s)
    cuts=sorted(cuts);nodes=[lo]
    for x,y in zip(cuts,cuts[1:]):nodes.extend(np.linspace(x,y,1+max(1,int(np.ceil((y-x)/step-1.e-8))))[1:])
    S=np.array(nodes);P=intersection(rec,S);centers=intersection(rec,.5*(S[:-1]+S[1:]))
    error=norm(.5*(P[1:,:2]+P[:-1,:2])-centers[:,:2],axis=1)
    assert np.all(np.diff(P[:,3])>0.)and max(error)<.003
    return P,centers,max(error)
def geometry():
    q,C=get('O2');routes=load('O2');rows=[];files=[Path(__file__),HERE/'target_pairs.py',HERE/'angular_geometry.py',HERE/'trace_operator.py',
       HERE/'board_base.py',BOARDS['O2'],JOB/'traj_geom_O2/curve.npz',JOB/'traj_geom_O2/task.json',JOB/'node_pilot_review/examples.csv']
    candidates=cread(JOB/'node_pilot_review/examples.csv')
    for src,(dst,ia,ib)in SITES.items():
        i=np.flatnonzero((q['source']==src)&(q['receiver']==dst)).item();j=q['reverse_row0'][i]
        a=packaged(routes[src-1]);b=packaged(routes[dst-1])
        assert a['id']==src and b['id']==dst
        s0=q['station_um'][i];t0=q['station_um'][j];start=s0-3400.;end=s0+1100.
        rec=dict(board='O2',source=src,receiver=dst,a=a,b=b,ia=ia,ib=ib,s_ref_um=s0,t_ref_um=t0,
             start_um=start,end_um=end,length_um=end-start,anchor_gap_um=q['gap_um'][i],anchor_angle_deg=q['angle_deg'][i],
             source_sha=a['route_sha256'],receiver_sha=b['route_sha256'],trace_row0=i,receiver_length_um=C.L[dst])
        A,B=curves(rec);assert A.blocks[0].k==0. and start>A.start and end<A.end
        u=start+np.arange(4501.);P=intersection(rec,u);g=norm(P[:,:2],axis=1)
        assert min(g)>=49.99999 and min(g[0],g[-1])>100. and max(abs(P[:,7]))<1.e-8
        assert int(np.sum(np.diff(np.signbit(P[:,0]))))==2
        assert abs(g[3400]-rec['anchor_gap_um'])<.001 and abs(abs(P[3400,4])-rec['anchor_angle_deg'])<.0001
        assert abs(P[3400,3]-t0)<.02
        rec['receiver_start_um']=P[0,3];rec['receiver_end_um']=P[-1,3]
        why,=[r['why']for r in candidates if int(r['source'])==src and int(r['receiver'])==dst]
        rec['selection']=why
        rows.append(dict(board='O2',source=src,receiver=dst,selection=why,source_sha=rec['source_sha'],receiver_sha=rec['receiver_sha'],
          source_start_um=start,source_end_um=end,receiver_start_um=P[0,3],receiver_end_um=P[-1,3],
          source_prefix_um=start,receiver_suffix_um=C.L[dst]-P[-1,3],length_um=rec['length_um'],
          start_center_um=g[0],end_center_um=g[-1],angle_start_deg=P[0,4],angle_end_deg=P[-1,4],
          near_anchor_um=g[3400],crossings=2,receiver_arc_index=ib[-1],absolute_valid=False))
        jwrite(f'pair{src}.json',rec)
        cwrite(f'profile{src}.csv',[dict(dx_um=p[0],dy_um=p[1],z_um=p[2],source_um=p[2]+start,receiver_um=p[3],yaw_deg=p[4],cos_angle=p[5],gap_um=gg)for p,gg in zip(P,g)])
        print(src,rows[-1],flush=True)
    cwrite('geometry.csv',rows);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(pairs=len(rows),angles='Positive if the receiving tangent points toward the positive transverse source X axis.',
       geometry='True 4.5 mm straight-source window on each board-specific emitter. Receiver station solves the exact intersection with each source normal.',
       selection='largest O2 C chart disagreement in amplitude and in dB',absolute_valid=False))
def histories(n):
    e=Engine(n);e.z.get=lru_cache(maxsize=4)(e.z.get)
    files=[Path(__file__),HERE/'angle_history.py',HERE/'states.py',HERE/'board_base.py',HERE/'angular_geometry.py',
       ROOT/'geometry.csv',ROOT/'task.json',SCRIPTS/'sem_forward.py',SCRIPTS/'sem.py',MODE,JOB/'signed_gauge/overlap.csv']
    rows=[];arrays={};summary=[];B=e.z.B
    for src in SITES:
        rec=data(src);files.append(ROOT/f'pair{src}.json')
        L=rec['length_um'];s=rec['start_um']+np.arange(4501.);P=intersection(rec,s);t=P[:,3]
        f=propagate(e,rec['a'],s,'source');R=propagate(e,rec['b'],t,'out')
        code='s'+str(src)+'_'
        arrays.update({code+'s_um':s,code+'t_um':t,code+'incident':f,code+'receiver_suffix':R,
           code+'carrier_in':np.exp(1j*B*(s+100.)),code+'carrier_out':np.exp(1j*B*(rec['receiver_length_um']-t+100.))})
        rec0=JOB/'sresp_O2/powers.npz';q0=JOB/'traj_geom_O2/curve.npz'
        da=dt=None
        if n in (24,28):
            files.extend([rec0,q0])
            with np.load(rec0)as m,np.load(q0)as d:
                h=d['broad_row0'][rec['trace_row0']]
                assert m['source'][h]==src
                da=norm(f[3400]-m[f'h{n}w_incident'][h])
                # Use the original receiving reference station for the check, not the generally distinct plane intersection.
                check=propagate(e,rec['b'],np.array([rec['t_ref_um']]),'out')[0]
                dt=norm(check-m[f'h{n}w_receiver_suffix'][h])
            assert max(da,dt)<1.e-7
        power=np.sum(abs(f)**2,axis=1);odd=np.sum(abs(f[:,1:])**2,axis=1)/power;gain=norm(R,2,axis=(1,2))
        for j in (0,3400,len(s)-1):
            rows.append(dict(board='O2',source=src,receiver=rec['receiver'],level=n,z_um=P[j,2],s_um=s[j],t_um=t[j],
               guided_power=power[j],odd_fraction=odd[j],X_rel_deg=np.angle(f[j,1]*f[j,0].conj(),deg=True),
               Y_rel_deg=np.angle(f[j,2]*f[j,0].conj(),deg=True),suffix_gain=gain[j],
               anchor_incident_replay=da,anchor_receiver_replay=dt,absolute_valid=False))
        summary.append(dict(source=src,entry_odd_fraction=odd[0],entry_power=power[0],max_suffix_gain=max(gain),max_source_power=max(power)))
        print(n,summary[-1],flush=True)
    np.savez_compressed('states.npz',carrier=B,**arrays)
    cwrite('operators.csv',e.log.values());cwrite('checkpoints.csv',rows);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(level=n,samples_per_pair=4501,summary=summary,
        phase='Carrier removed, complex carrier multipliers preserved with 100 um launch and readout leads. Ordered modes F,+X,+Y.',
        coverage='Actual route from input to each source station and the full isolated receiver suffix from each matching receiver station.',
        omissions='Local intervention retains three guided modes. Does not supply full vector input or radiation.',absolute_valid=False))
def source_axis(letter,limits,h):
    key=''if letter==0 else'_y';lo=limits['boundary_min'+key];hi=limits['boundary_max'+key]
    m=round((hi-lo)/h);assert abs(m*h-(hi-lo))<1.e-7
    return np.linspace(lo,hi,m+1)
def build(rec,tier):
    h,dz,pad,step,order=MESHS[tier]
    P,centers,error=sample(rec,step)
    limits={}
    for j,suffix in enumerate(['','_y']):
        limits['boundary_min'+suffix]=round(math.floor((min(0.,min(P[:,j]))-pad)/h)*h,8)
        limits['boundary_max'+suffix]=round(math.ceil((max(0.,max(P[:,j]))+pad)/h)*h,8)
    base=exact_source(make([(rec['length_um'],0.,0.)],dx=h,dz=dz,pad=28.,lead=0.,order=order))
    code=envelope(base,limits).decode().replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    code=code.replace('launch_file = basis0.dat','launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    assert len(re.findall(r'(?m)^segment \d+',code))==1
    active=[];off=[]
    for j,(u,v)in enumerate(zip(P,P[1:]),2):
        attrs={title+'.'+key:round(float(value),11)for title,z in [('begin',u),('end',v)]for key,value in zip('xyz',z)}
        displacement=(v[:2]-u[:2])/(v[2]-u[2])
        assert abs(displacement[1])<1.e-7
        for name,b in zip(('width','height'),displacement):attrs['begin.'+name]=attrs['end.'+name]=7.*np.sqrt(1.+b*b)
        active.append('\n'+block('segment '+str(j),attrs))
        off.append('\n'+block('segment '+str(j),dict(**attrs,profile_type='PROF_INACTIVE')))
    common='pathway 2\n'+''.join('\t'+str(j)+'\n'for j in range(2,len(P)+1))+'end pathway\n'
    for k,kind in ((8,'MONITOR_FILE_POWER'),(11,'MONITOR_FILE_PHASE')):
        for j,f in enumerate(BFILES):
            common+=block('monitor '+str(k+j),dict(pathway=2,monitor_type=kind,monitor_file=f,monitor_tilt=1))
    live=(code+''.join(active)+common).encode('ascii');blank=(code+''.join(off)+common).encode('ascii')
    assert live==blank.replace(b'\tprofile_type = PROF_INACTIVE\n',b'')
    assert bounds(live)==bounds(blank)==limits
    mid=rec['length_um']*.5+2.;center=intersection(rec,np.array([rec['start_um']+mid]))[0]
    meta={k:rec[k]for k in ('board','source','receiver','start_um','end_um','length_um','receiver_start_um','receiver_end_um',
       'source_sha','receiver_sha','s_ref_um','t_ref_um','anchor_gap_um','anchor_angle_deg','receiver_length_um','selection')}
    meta.update(tier=tier,x_um=h,dz_um=dz,pad_um=pad,step_um=step,pade=order,window=limits,
        points=P.tolist(),chords=len(P)-1,peak_chord_error_um=error,mid_z_um=mid,mid_xy=center[:2].tolist(),
        active_sha=sha(live),blank_sha=sha(blank),source_basis='isolated h28w projected onto SEM scalar straight modes at actual station, deterministic phase')
    return meta,live,blank
def setup(src,tier):
    rec=data(src);meta,live,blank=build(rec,tier);h=meta['x_um']
    station=JOB/'arc_history_28';arrays=table(station/'states.npz');code='s'+str(src)+'_'
    x,y=[source_axis(j,meta['window'],h)for j in range(2)];X,Y=np.meshgrid(x,y)
    full=Full(table(MODE));S=full(X.ravel(),Y.ravel())[0]
    Q,defect=readset(S,h)
    f=arrays[code+'incident'][0];input0=f@Q;field=input0.reshape(X.shape)
    P=norm(field)**2*h*h;assert abs(P-norm(f)**2)<1.e-10
    check=Q.conj()@input0*(h*h);assert norm(check-f)<1.e-10
    native=surface(x,y).reshape(3,-1);native=native/norm(native,axis=1)[:,None]/h
    change=native.conj()@Q.T*h*h
    assert min(abs(np.diag(change)))>.94
    incident=Path('incident.fld')
    serialize(incident,x,y,field)
    meta.update(incident_sha=sha(incident),input_power=P,gram_error=defect,grid_nx=len(x),grid_ny=len(y),
             input_odd_fraction=norm(f[1:])**2/P,source_station_um=float(arrays[code+'s_um'][0]))
    for name,data0 in [('live',live),('blank',blank),('idx_live',live),('idx_blank',blank)]:
        root=taskdir(src,tier,name);root.mkdir(exist_ok=True,parents=True)
        for f0 in BFILES:write_once(root/f0,(BASIS/f0).read_bytes())
        write_once(root/'design.ind',data0)
        write_once(root/'incident.fld',incident.read_bytes())
        assert sha(root/'incident.fld')==meta['incident_sha']
    np.savez_compressed('launch.npz',grid_x=x,grid_y=y,input_state=f,source_projector=Q,initial_field=field,native_vs_sem=change)
    cwrite('geometry.csv',[dict(x_um=p[0],y_um=p[1],z_um=p[2],receiver_s_um=p[3],yaw_deg=p[4])for p in meta['points']])
    jwrite('meta.json',meta)
    jwrite('checks.json',dict(source=src,tier=tier,incident_power=P,lateral_gram_defect=defect,
        overlap_min=min(abs(np.diag(change))),orthogonal_projection_error=norm(check-f),
        copies=4,active_and_blank_differ_only_by_second_core=True,absolute_valid=False))
    cwrite('sources.csv',manifest([Path(__file__),HERE/'angular_geometry.py',HERE/'native_projection.py',HERE/'paired_control.py',HERE/'mixed530.py',
       SCRIPTS/'beam.py',HERE/'board_base.py',HERE/'flux_fields.py',MODE,SEM/'spectral.py',station/'states.npz',station/'task.json',
       ROOT/f'pair{src}.json',ROOT/'task.json',*(BASIS/f for f in BFILES)]))
    print(src,tier,len(x),len(y),P,meta['peak_chord_error_um'])
def initial():
    geo=('arc_geometry','arc_pair.py',['geometry'],['checks.json','geometry.csv','profile124.csv','profile169.csv','pair124.json','pair169.json','sources.csv'],
       dict(lane='post',ram=360,priority=8.75,deps=['board_node_pilot_review','board_traj_geom_O2']))
    jobs=[geo]
    for j,n in enumerate([28,24,32]):
        jobs.append((f'arc_history_{n}','arc_pair.py',['history',str(n)],['checks.json','states.npz','operators.csv','checkpoints.csv','sources.csv'],
         dict(lane='num',ram=701 if n<32 else 960,priority=11.94+.003*j,group='board_true_core',limit=3,
              deps=['board_arc_geometry','board_signed_gauge','board_sresp_O2'])))
    return feed('arc_independent_prelude',jobs)
if __name__=='__main__':
    if sys.argv[1]=='geometry':geometry()
    elif sys.argv[1]=='history':histories(int(sys.argv[2]))
    elif sys.argv[1]=='setup':setup(int(sys.argv[2]),sys.argv[3])
