"""Identical full-aperture restarts of the same projected three-mode prefix in real and synthetic receiver geometries."""
from contact476 import *
from arc_pair import make,exact_source,bounds,envelope,block,write_once,serialize,source_axis,BASIS,BFILES,surface,readset,Full,SEM
from native_projection import qpow
import re
BRANCHES=('live','blank','straight','straight_blank')
def decks(rec,tier):
    h,dz,pad,step,order=TIERS[tier]
    real=sample(rec,step,False);flat=sample(rec,step,True);z=real['z'];assert np.array_equal(z,flat['z'])
    assert norm(real['Q'][-1]-flat['Q'][-1])<1.e-6 and norm(real['V'][-1]-flat['V'][-1])<1.e-7
    limits={}
    for j,suffix in enumerate(('','_y')):
        x=np.r_[real['Q'][:,j],flat['Q'][:,j],0.]
        limits['boundary_min'+suffix]=round(math.floor((min(x)-pad)/h)*h,8)
        limits['boundary_max'+suffix]=round(math.ceil((max(x)+pad)/h)*h,8)
    base=exact_source(make([(SPAN,0.,0.)],dx=h,dz=dz,pad=28.,lead=0.,order=order))
    a=envelope(base,limits).decode().replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    a=a.replace('launch_file = basis0.dat','launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    common='\npathway 2\n'+''.join('\t'+str(j)+'\n'for j in range(2,len(z)+1))+'end pathway\n'
    for k,kind in [(8,'MONITOR_FILE_POWER'),(11,'MONITOR_FILE_PHASE')]:
        for j,f in enumerate(BFILES):common+=block('monitor '+str(k+j),dict(pathway=2,monitor_type=kind,monitor_file=f,monitor_tilt=1))
    def code(p,on):
        segments=[]
        for j,ab in enumerate(p['width']):
            r={end+'.'+k:round(float(x),11)for end,i in [('begin',j),('end',j+1)]for k,x in zip('xyz',(*p['Q'][i],z[i]))}
            for dim,value in zip(('width','height'),ab):
                r['begin.'+dim]=r['end.'+dim]=round(float(value),10)
            if not on:r['profile_type']='PROF_INACTIVE'
            segments.append('\n'+block('segment '+str(j+2),r))
        return (a+''.join(segments)+common).encode('ascii')
    deck={branch:code(flat if branch.startswith('straight') else real,'blank'not in branch)for branch in BRANCHES}
    assert all(bounds(s)==limits for s in deck.values())
    for on,off in [('live','blank'),('straight','straight_blank')]:assert deck[on]==deck[off].replace(b'\tprofile_type = PROF_INACTIVE\n',b'')
    assert deck['live']!=deck['straight']
    meta={k:v for k,v in rec.items()if k not in ('a','b','immediate_maximum')}
    meta.update(grid_um=h,dz_um=dz,pad_um=pad,chord_um=step,pade=order,window=limits,chords=len(z)-1,tier=tier,
       chord_max_um=float(max(real['chord_error'])),rectangle_error_um=float(max(real['rectangle_error'])),
       control_chord_max_um=float(max(flat['chord_error'])),control_rectangle_error_um=float(max(flat['rectangle_error'])),
       actual_mid=project(rec,np.array([1000.]))['Q'][0].tolist(),control_mid=project(rec,np.array([1000.]),True)['Q'][0].tolist(),
       index_slice_um=1000.,design_sha={branch:sha(s)for branch,s in deck.items()})
    return meta,real,flat,deck
def setup(tier):
    rec=record();meta,real,flat,deck=decks(rec,tier);h=meta['grid_um']
    p=JOB/'contact476_history_28';states=table(p/'states.npz');f=states['incident'][0]
    x,y=[source_axis(j,meta['window'],h)for j in range(2)]
    X,Y=np.meshgrid(x,y);F=Full(table(MODE));S,g=readset(F(X.ravel(),Y.ravel())[0],h)
    u=f@S;P=qpow(u)*h*h;assert abs(qpow(f)-P)<1.e-8
    err=norm(S.conj()@u*h*h-f);assert err<1.e-8
    B=surface(x,y).reshape(3,-1);B=B/norm(B,axis=1)[:,None]/h
    cross=B.conj()@S.T*h*h
    assert min(abs(np.diag(cross)))>.94
    field=u.reshape(X.shape);input_path=Path('incident.fld');serialize(input_path,x,y,field)
    meta.update(incident_sha=sha(input_path),guided_power=P,odd_fraction=qpow(f[1:])/P,gram_deviation=g,
        nx=len(x),ny=len(y),minimum_native_overlap=min(abs(np.diag(cross))))
    for branch,design in deck.items():
        for target in (branch,'idx_'+branch):
            d=path(tier,target);d.mkdir(parents=True,exist_ok=True)
            write_once(d/'design.ind',design);write_once(d/'incident.fld',input_path.read_bytes())
            for name0 in BFILES:write_once(d/name0,(BASIS/name0).read_bytes())
            assert sha(d/'incident.fld')==meta['incident_sha']
    np.savez_compressed('launch.npz',grid_x=x,grid_y=y,initial_field=field,input_state=f,native_overlap=cross,source_projector=S)
    np.savez_compressed('real.npz',**real);np.savez_compressed('straight.npz',**flat)
    cwrite('geometry.csv',rows(real,'real')+rows(flat,'synthetic_straight'))
    jwrite('meta.json',meta)
    jwrite('checks.json',dict(tier=tier,power=P,odd_fraction=meta['odd_fraction'],reproject_error=err,identical_launch_files=8,
      blank_decks_differ_only_by_passive_material=True,common_exit_pose=True,absolute_valid=False))
    cwrite('sources.csv',manifest([Path(__file__),HERE/'contact476.py',HERE/'terminal_pair.py',HERE/'arc_pair.py',HERE/'board_base.py',
       HERE/'mixed530.py',HERE/'paired_control.py',HERE/'angular_geometry.py',HERE/'native_projection.py',HERE/'flux_fields.py',MODE,
       SCRIPTS/'beam.py',SEM/'spectral.py',GE/'pair.json',GE/'task.json',p/'states.npz',p/'task.json',*(BASIS/f for f in BFILES)]))
    print(tier,len(x),len(y),meta['chord_max_um'],meta['rectangle_error_um'],P,meta['odd_fraction'],flush=True)
def register(batch,levels):
    jobs=[]
    for tier,q in levels:
        jobs.append((name(tier,'setup'),'contact476_setup.py',[tier],['meta.json','geometry.csv','launch.npz','incident.fld','real.npz','straight.npz','checks.json','sources.csv'],
         dict(lane='post',ram=638,priority=8.52,deps=['board_contact476_geometry','board_contact476_history_28'])))
        cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
        for j,branch in enumerate(BRANCHES):
            jobs.append((name(tier,'idx_'+branch),'',[],['out.ipf'],dict(lane='cpu',ram=330,priority=q-.012+j*.001,group='board_vertical_native',limit=1,
                cmd=cmd+['index_profile=1','domain_min=1000.','domain_max=1000.','slice_display_mode=DISPLAY_CONTOURMAPXY'],threads=1,
                timeout=3600,deps=['board_'+name(tier,'setup')])))
            jobs.append((name(tier,branch),'',[],['out.fld','out.mon'],dict(lane='cpu',ram=478,priority=q+.002*j,group='board_vertical_native',limit=1,
                cmd=cmd+[f'monitor_step_size={TIERS[tier][1]}'],threads=1,timeout=24000,
                deps=['board_'+name(tier,'idx_'+m)for m in BRANCHES])))
    return feed(batch,jobs)
if __name__=='__main__':setup(sys.argv[1])
