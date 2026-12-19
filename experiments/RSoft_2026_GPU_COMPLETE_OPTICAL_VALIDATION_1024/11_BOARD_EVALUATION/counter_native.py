"""Mixed forward native continuation between input-facing O2 arms 387 and 396."""
from witness_pair import *
from native_projection import qpow
ASEC=JOB/'targets/directed_14.csv'
ROUTES=JOB/'targets/routes_analytic.json'
RBASE=JOB/'reverse/reverse_predictions.csv'
TARGETS=(387,396)
def section(src):
    k=783-src
    rows=[t for t in cread(ASEC) if t['board']=='O2' and int(t['source'])==src and int(t['receiver'])==k]
    r,=rows
    assert r['sense']=='counter' and abs(float(r['angle_deg'])-180.)<1.e-8
    routes=jread(ROUTES)['O2'];x=routes[str(src)];y=routes[str(k)]
    assert x['route_sha256']==r['source_hash'] and y['route_sha256']==r['receiver_hash']
    a=x['analytic'][int(r['piece_i'])];b=y['analytic'][int(r['piece_j'])]
    assert a['kind']==b['kind']=='line3'
    for v,s in [('t',-1.),('frame_x',-1.),('frame_y',1.)]:
        assert norm(np.array(a[v])-s*np.array(b[v]))<1.e-12
    dx,dy,L,L0,L1,R0,R1=[float(r[c])for c in ['dx_um','dy_um','length_mm','source_s0_mm','source_s1_mm','receiver_s_at_source0_mm','receiver_s_at_source1_mm']]
    assert max(abs(L-5.75),abs(L1-L0-L),abs(R0-R1-L),abs(dx-10.25238336527),abs(abs(dy)-50.))<1.e-8
    assert a['s0_mm']-1.e-8<L0 and L1<a['s1_mm']+1.e-8
    assert b['s0_mm']-1.e-8<R1 and R0<b['s1_mm']+1.e-8
    def pt(arm,s):return np.array(arm['p'])+np.array(arm['t'])*(s-arm['s0_mm'])
    for u,v in ((L0,R0),(L1,R1)):
        assert norm(1000.*(pt(b,v)-pt(a,u))-dx*np.array(a['frame_x'])-dy*np.array(a['frame_y']))<1.e-7
    ah=[row for row in cread(RBASE)if int(row['source'])==src and row['level']=='s28w']
    ref,=ah
    assert abs(float(ref['other_prefix_mm'])-R1)<1.e-8
    lead=[[100.,0.,0.]]+clip(x,0.,L0)
    L=5750.
    assert abs(sum(t[0]for t in lead)-100.-1000*L0)<1.e-6
    return dict(board='O2',source=src,receiver=k,src_sha=r['source_hash'],rx_sha=r['receiver_hash'],
        s0_um=L0*1000.,s1_um=L1*1000.,rx_start_um=R0*1000.,rx_end_um=R1*1000.,L=L,gap_um=float(r['gap_um']),
        sref_um=L0*1000.,tref_um=R0*1000.,angle_deg=180.,odd_anchor=float(ref['incident_higher_fraction']),knots_um=[0.,L],
        sequence=[[L,0.,0.]],lead=lead,dx=dx,dy=dy,points=[[dx,dy,0.,R0*1000.,1.,180.,180.],[dx,dy,L,R1*1000.,1.,180.,180.]],
        source_input=x['source'],nominal_source_output=x['receiver'],nominal_other_output=y['receiver'],accessible_other_input=y['source'],
        requested=f'IN_{src} to OUT_{k}',simulated=f'IN_{src} to {L:g} um local section exit toward IN_{k}',
        basis='Both local monitors follow source +s. Reversed receptor frame X changes sign, Y retained. No second reversal.',
        nominal_output_db=None,nominal_absolute_valid=False)
def build(rec,tier):
    h,dz,pad,order,step=SETTINGS[tier];meta=rec.copy();p=rec['points'][0];q=rec['points'][1]
    L=rec['L'];lead=rec['lead'];pL=sum(v[0]for v in lead);ds=pL/round(pL/dz)
    w={}
    for k,suf in enumerate(['','_y']):
        w['boundary_min'+suf]=math.floor((min(0.,p[k])-pad)/h)*h
        w['boundary_max'+suf]=math.ceil((max(0.,p[k])+pad)/h)*h
    extent=math.ceil(max(abs(a)for a in w.values())+6.)
    def primary(seq,delta):
        code=exact_source(make(seq,dx=h,dz=delta,pad=extent,lead=0.,order=order))
        code=code.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
        return envelope(code,w)
    before=primary(lead,ds)
    base=primary(rec['sequence'],dz).decode().replace('launch_file = basis0.dat','launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
    assert 'launch_file = incident.fld' in base
    section={end+'.'+key:round(float(z),11)for end,v in [('begin',p),('end',q)]for key,z in zip('xyz',v)}
    common='pathway 2\n\t2\nend pathway\n'
    for i,label in [(8,'MONITOR_FILE_POWER'),(11,'MONITOR_FILE_PHASE')]:
        for j,f in enumerate(BFILES):
            common+=block('monitor '+str(i+j),dict(pathway=2,monitor_type=label,monitor_file=f,monitor_tilt=1))
    def deck(a):return (base+'\n'+block('segment 2',a)+'\n'+common).encode('ascii')
    live=deck(section);blank=deck(dict(**section,profile_type='PROF_INACTIVE'))
    assert live==blank.replace(b'\tprofile_type = PROF_INACTIVE\n',b'')
    assert bounds(before)==bounds(live)
    meta.update(tier=tier,x_um=h,dz_um=dz,pad_um=pad,pade=order,geometry_step_um=L,chords=1,max_chord_deviation_um=0.,
        window=w,mid_z_um=L/2,mid_xy=p[:2],mid_kx=0.,mid_ky=0.,source_length_um=pL,prefix_step_um=ds,
        calculated_start_angle_deg=180.,calculated_end_angle_deg=180.,native_entry='raw .fld from isolated centered source',
        live_sha=sha(live),blank_sha=sha(blank),src_sha_deck=sha(before),geometry_sha=sha(ASEC))
    return meta,before,live,blank

def prepare(batch,tiers):
    jobs=[]
    for tier,pri in tiers:
        for source in TARGETS:
            rec=section(source)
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
                  priority=prio,threads=1,ram=320,timeout=36000,deps=['board_'+dd[x].name for x in dep]+['board_targets','board_reverse'])))
            q=pri+.001*(source==396)
            native('src',[],[f"monitor_step_size={meta['prefix_step_um']}"],['out.fld','out.mon'],q)
            jobs.append((dd['join'].name,'counter_native.py',['join',str(source),tier],['input.csv','checks.json','sources.csv'],
                      dict(priority=7.52,lane='post',ram=560,deps=['board_'+dd['src'].name])))
            for side in ('live','blank'):
                z=meta['mid_z_um'];key='idx_'+side
                native(key,['join'],['index_profile=1',f'domain_min={z}',f'domain_max={z}','slice_display_mode=DISPLAY_CONTOURMAPXY'],['out.ipf'],q-.06)
                native(side,['join',key],[f"monitor_step_size={meta['dz_um']}"],['out.fld','out.mon'],q-.04)
            jobs.append((dd['summary'].name,'counter_observe.py',[str(source),tier],['pair.csv','profiles.npz','endpoints.csv','checks.json'],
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
        d/'task.json',d/'design.ind',d/'out.mon',d/'out.fld',d/'meta.json',ASEC,ROUTES,RBASE,HERE/'witness_pair.py']))
    jwrite('checks.json',dict(source=src,tier=tier,launch_copies=4,identical=True,unmodified=True,normalized_window_delta_db=delta))
if __name__=='__main__':
    if sys.argv[1]=='join':join(int(sys.argv[2]),sys.argv[3])
