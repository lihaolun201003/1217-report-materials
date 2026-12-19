"""Build the two matched 2026 controls from projected actual isolated prefixes."""
from terminal_pair import *
from native_projection import qpow
def basis(full,X,Y,point,M,h):
    assert norm(M.T@M-np.eye(3))<1.e-7 and M[2,2]>.5
    u,v,z=(np.column_stack((X.ravel()-point[0],Y.ravel()-point[1],np.zeros(X.size)))@M).T
    p=full(u,v)[0]*np.exp(1j*full.d['beta'][:,None]*z[None,:])*np.sqrt(M[2,2])
    return readset(p,h)
def bases(F,x,y,p,i,h):
    X,Y=np.meshgrid(x,y);S,gs=basis(F,X,Y,p['P'][i],p['U'][i],h);R,gr=basis(F,X,Y,p['Q'][i],p['V'][i],h)
    A=R.conj()@S.T*h*h
    T,gt=readset(R-A.conj()@S,h)
    assert norm(T.conj()@S.T*h*h)<1.e-8
    return S,R,T,A,(gs,gr,gt)
def slab(rec,tier):
    src=rec['source'];h,dz,pad,step,order=LEVELS[src][tier];p=sample(rec,step);z=p['z'];m=len(z)-1
    hlim={}
    for j,mark in enumerate(('','_y')):
        x=np.r_[p['P'][:,j],p['Q'][:,j]]
        hlim['boundary_min'+mark]=round(math.floor((min(x)-pad)/h)*h,8)
        hlim['boundary_max'+mark]=round(math.ceil((max(x)+pad)/h)*h,8)
    window=math.ceil(max(abs(v)for v in hlim.values())+4.)
    base=exact_source(make(rec['sequence'],dx=h,dz=dz,pad=window,lead=0.,order=order))
    code=envelope(base,hlim).decode().replace('slice_output_format = OUTPUT_AMPLITUDE','slice_output_format = OUTPUT_NONE')
    code=code.replace('launch_file = basis0.dat','launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    parts=re.findall(r'(?ms)^segment \d+\n.*?^end segment\n',code)
    assert len(parts)==(2 if src==396 else 1)
    if src==396:assert 'COMBINE_ADD'in parts[1]
    for v in parts:code=code.replace(v,'')
    paths='pathway 1\n\t1\nend pathway\n'
    assert code.count(paths)==1
    code=code.replace(paths,'')
    def segment(k,key,i,on):
        attrs={end+'.'+dim:round(float(a),11)for end,j in [('begin',i),('end',i+1)]for dim,a in zip('xyz',(*p[key][j],z[j]))}
        for dim,x in zip(('width','height'),p[key+'_width'][i]):attrs['begin.'+dim]=attrs['end.'+dim]=x
        if not on:attrs['profile_type']='PROF_INACTIVE'
        return '\n'+block('segment '+str(k),attrs)
    if src==396:
        code+='\n'+parts[0];r=2
    else:
        code+=''.join(segment(i+1,'P',i,True)for i in range(m));r=m+1
    end=''
    if src==396:end+='\n'+re.sub(r'^segment \d+\n','segment '+str(r+m)+'\n',parts[1])
    for a,items in [(1,range(1,r)),(2,range(r,r+m))]:
        end+='\npathway '+str(a)+'\n'+''.join('\t'+str(i)+'\n'for i in items)+'end pathway\n'
    for k,kind in [(8,'MONITOR_FILE_POWER'),(11,'MONITOR_FILE_PHASE')]:
        for j,f in enumerate(BFILES):
            end+=block('monitor '+str(k+j),dict(pathway=2,monitor_type=kind,monitor_file=f,monitor_tilt=1))
    live,blank=[(code+''.join(segment(r+i,'Q',i,on)for i in range(m))+end).encode('ascii')for on in (True,False)]
    assert bounds(live)==bounds(blank)==hlim and live==blank.replace(b'\tprofile_type = PROF_INACTIVE\n',b'')
    assert all(max(p[key+'_error'])<.004 for key in ('P','Q'))
    mid=rec['half_um']+1.;c=mode(rec,np.array([1.]))
    meta={k:v for k,v in rec.items()if k not in ('a','b')}
    meta.update(tier=tier,grid_um=h,dz_um=dz,pad_um=pad,step_um=step,pade=order,window=hlim,mid_z_um=mid,
        mid_source_xy_um=c['P'][0].tolist(),mid_passive_xy_um=c['Q'][0].tolist(),
        live_sha=sha(live),blank_sha=sha(blank),source_chord_error_um=max(p['P_error']),receiver_chord_error_um=max(p['Q_error']),
        source_rectangle_error_um=max(p['P_shear']),receiver_rectangle_error_um=max(p['Q_shear']),
        source_chords=1 if src==396 else m,receiver_chords=m)
    return meta,p,live,blank
def setup(src,tier):
    rec=record(src);meta,p,live,blank=slab(rec,tier);h=meta['grid_um']
    ref=JOB/'terminal_history_28';q=table(ref/'states.npz');key=f's{src}_'
    x,y=[source_axis(j,meta['window'],h)for j in (0,1)]
    X,Y=np.meshgrid(x,y)
    F=Full(table(MODE))
    S,g=basis(F,X,Y,p['P'][0],p['U'][0],h)
    f=q[key+'incident'][0];u=(f@S).reshape(X.shape)
    measured=S.conj()@u.ravel()*h*h;error=norm(measured-f);assert error<1.e-8
    P=qpow(u)*h*h;assert abs(P-qpow(f))<1.e-8
    assert abs(q[key+'s_um'][0]-p['s'][0])<1.e-6
    assert abs(q[key+'t_um'][-1]-p['t'][-1])<1.e-6
    incident=Path('incident.fld');serialize(incident,x,y,u)
    meta.update(incident_sha=sha(incident),input_power=P,odd_fraction=qpow(f[1:])/P,grid_nx=len(x),grid_ny=len(y),
       gram_defect=g,source_basis='Tilted +i beta delta_t, F,+X,+Y, scalar h28w incoming state at the source entrance station')
    for stage,code in [('live',live),('blank',blank),('idx_live',live),('idx_blank',blank)]:
        dest=folder(src,tier,stage);dest.mkdir(parents=True,exist_ok=True)
        for name in BFILES:write_once(dest/name,(BASIS/name).read_bytes())
        write_once(dest/'design.ind',code);write_once(dest/'incident.fld',incident.read_bytes())
        assert sha(dest/'incident.fld')==meta['incident_sha']
    np.savez_compressed('launch.npz',grid_x=x,grid_y=y,input_state=f,source_projector=S,initial_field=u)
    np.savez_compressed('geometry.npz',**p)
    cwrite('geometry.csv',rowfmt(p));jwrite('meta.json',meta)
    jwrite('checks.json',dict(source=src,tier=tier,terminal='IN',power=P,native_input_amplitude_error=error,gram_defect=g,
      source_rectangle_error_um=meta['source_rectangle_error_um'],receiver_rectangle_error_um=meta['receiver_rectangle_error_um'],
      copied_launches=4,only_receiver_material_toggled=True,absolute_valid=False))
    cwrite('sources.csv',manifest([Path(__file__),HERE/'terminal_pair.py',HERE/'local_axes.py',HERE/'angular_geometry.py',
       HERE/'native_projection.py',HERE/'paired_control.py',HERE/'mixed530.py',SCRIPTS/'beam.py',HERE/'board_base.py',HERE/'flux_fields.py',
       MODE,SEM/'spectral.py',ref/'states.npz',ref/'task.json',GE/f'pair{src}.json',GE/'task.json',*(BASIS/f for f in BFILES)]))
    print(src,tier,len(x),len(y),P,meta['source_rectangle_error_um'],meta['receiver_rectangle_error_um'],flush=True)
def register(name,levels):
    jobs=[]
    for src,tier,q in levels:
        def key(v):return ident(src,tier,v)
        jobs.append((key('setup'),'terminal_setup.py',[str(src),tier],
           ['launch.npz','incident.fld','geometry.csv','geometry.npz','meta.json','checks.json','sources.csv'],
           dict(lane='post',ram=621,priority=8.39,deps=['board_terminal_history_28','board_terminal_geometry'])))
        cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']
        mid=SITES[src][2]+1.
        for side in ['live','blank']:
            check=['index_profile=1',f'domain_min={mid}',f'domain_max={mid}','slice_display_mode=DISPLAY_CONTOURMAPXY']
            jobs.append((key('idx_'+side),'',[],['out.ipf'],dict(lane='cpu',ram=440,threads=1,priority=q-.004,
               group='board_reverse_native',limit=1,cmd=cmd+check,timeout=3600,deps=['board_'+key('setup')])))
            jobs.append((key(side),'',[],['out.fld','out.mon'],dict(lane='cpu',ram=569,threads=1,priority=q+.001*(side=='blank'),
               group='board_reverse_native',limit=1,cmd=cmd+[f'monitor_step_size={LEVELS[src][tier][1]}'],timeout=30000,
               deps=['board_'+key('idx_live'),'board_'+key('idx_blank')])))
    return feed(name,jobs)
if __name__=='__main__':setup(int(sys.argv[1]),sys.argv[2])
