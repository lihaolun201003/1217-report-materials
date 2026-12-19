"""Signed analytic reconstruction in the tangent frame of the primary at the midpoint.
All lengths are micrometres. Secondary axes are folded only as material centerlines.
"""
from p8_common import *
from math import cos,sin,asin,tan,radians,degrees
from functools import lru_cache
@lru_cache(maxsize=1)
def events():
    return {(r['board'],int(r['event']),int(r['source'])):r for r in rows(EVENTS)}
LABELS={'G':('G4',535,542),'V':('variable_radius',366,369)}
def highrisk(label):
    board,one,two=LABELS[label]
    a=events()[board,one,699];b=events()[board,two,699]
    assert [a['neighbor'],b['neighbor']]==['15','16']
    assert a['primary_first']==a['primary_last']==b['primary_first']==b['primary_last']
    d=1000*(float(b['primary_station_mm'])-float(a['primary_station_mm']))
    assert abs(float(b['primary_before_um'])-float(a['primary_before_um'])-d)<1e-5
    assert len({r['k1_'+k] for r in (a,b) for k in ('before','after')})==1
    return a,b,d
def axis(x,z,t,k,y=0.):return dict(x0=x,z0=z,theta_rad=t,kappa_um_inv=k,y=y)
def at(arm,z):
    x,t,k=arm['x0'],arm['theta_rad'],arm['kappa_um_inv']
    dz=z-arm['z0']
    if k==0:return x+dz*tan(t),t,dz/cos(t)
    u=asin(sin(t)+k*dz)
    return x+(cos(t)-cos(u))/k,u,(u-t)/k
def segment(i,arm,active,L):
    x0,t0,_=at(arm,0.);x1,t1,_=at(arm,L)
    h=arm['y'];k=arm['kappa_um_inv']
    lines=[f'segment {i}',f'\tbegin.x = {x0:.12f}',f'\tbegin.y = {h:.12f}','\tbegin.z = 0',
           f'\tend.x = {x1:.12f}',f'\tend.y = {h:.12f}',f'\tend.z = {L:.12f}']
    if k:
        lines+=['\tposition_taper = TAPER_ARC','\tarc_type = ARC_FREE',f'\tarc_radius = {abs(1/k):.12f}',
              f'\tarc_iangle = {degrees(t0):.12f}',f'\tarc_fangle = {degrees(t1):.12f}']
    else:
        w=7./cos(t0)
        lines+=[f'\tbegin.width = {w:.12f}',f'\tend.width = {w:.12f}']
    if not active:lines.append('\tprofile_type = PROF_INACTIVE')
    lines+=['end segment']
    return '\n'.join(lines)+'\n'
def monitor_block(n,path,mode):
    if mode is None:body=['pathway = 0','monitor_type = MONITOR_TOTAL_POWER','monitor_mode = 0','monitor_tilt = 0']
    else:body=[f'pathway = {path}','monitor_type = MONITOR_FILE_POWER',f'monitor_file = basis{mode}.dat',f'monitor_mode = {mode}','monitor_tilt = 1']
    return f'monitor {n}\n\t'+'\n\t'.join(body)+'\nend monitor\n'
COMMON=['-hide','design.ind','prefix=out','wait=0','num_threads=1']
def deck(meta,active,track_neighbor=False):
    L=meta['z_length_um'];axes=meta['axes'];x,y=meta['x_half_um'],meta['y_half_um']
    assert len(active)==len(axes)-1
    body=[f'{k} = {v}' for k,v in dict(launch_align_file=1,launch_tilt=1,launch_pathway=1,
      launch_type='LAUNCH_FILE',launch_file=meta.get('launch_file','basis0.dat'),sim_tool='ST_BEAMPROP',dimension=3,eim=0,structure='STRUCT_CHANNEL',
      profile_type='PROF_STEPINDEX',free_space_wavelength=1.31,background_index=1.5,delta=.0065,width=7.,height=7.,
      grid_size=meta['dx'],grid_size_y=meta['dx'],boundary_min=-x,boundary_max=x,boundary_min_y=-y,boundary_max_y=y,
      alpha=0,background_alpha=0,vector=0,step_size=meta['dz'],bc_type=meta.get('boundary','BC_STBC'),
      scheme='SCHEME_CN',field_output_format='OUTPUT_AMP_PHASE_3D',monitor_output=1,pade_order=meta['pade'],
      pade_order_denominator=meta['pade'],slice_display_mode='DISPLAY_CONTOURMAPXZ',slice_step_size=20,
      slice_output_format='OUTPUT_NONE',slice_output_both=1).items()]
    if meta.get('pml_um'):
        assert meta['boundary']=='BC_PML'
        body+=['pml_width_x = '+str(meta['pml_um']),'pml_width_y = '+str(meta['pml_um'])]
    body.append('')
    for i,(arm,live) in enumerate(zip(axes,[True,*active]),1):
        body.append(segment(i,arm,live,L))
        if i==1 or track_neighbor:body.append(f'pathway {i}\n\t{i}\nend pathway\n')
    for n,k in enumerate([0,None,1,2],1):body.append(monitor_block(n,1,k))
    if track_neighbor:
        for j in range(len(active)):
            for k in (0,1,2):body.append(monitor_block(5+3*j+k,2+j,k))
    return '\n'.join(body)
def cluster(label,extra=0.,shift=0.,dx=.25,dz=.35,pade=2,pad=0.,offset=0.,reversed_path=False):
    a,b,real_d=highrisk(label)
    d=real_d+shift
    l=float(a['half_um'])+extra;r=float(b['half_um'])+extra
    assert d>l+r and min(float(a['primary_before_um'])-l,float(b['primary_after_um'])-r)>0
    k=float(a['k1_before'])*1e-3
    length=d+l+r
    z0=sin(k*length/2)/k
    L=2*z0
    x0=-(1-cos(k*length/2))/(2*k)+offset
    ref=axis(x0,z0,0.,k)
    axes=[ref];locations=[]
    for v,s in [(a,l-length/2),(b,l+d-length/2)]:
        assert v['k2_before']==v['k2_after']
        z=z0+sin(k*s)/k
        x,phi,station=at(ref,z)
        assert abs(station-s)<1e-7
        angle=radians(float(v['folded_deg']))
        sec=axis(x,z,phi+angle,float(v['k2_before'])*.001)
        for end in (0.,L):
            X,T,S0=at(sec,end)
            assert abs(T)<.6 and abs(S0)<min(float(v['other_before_um']),float(v['other_after_um'])),(v['event'],end,S0)
        axes.append(sec);locations.append(z)
    if reversed_path:
        # z changes direction and x is held fixed. Curvature in this projected frame stays unchanged.
        axes=[axis(a['x0'],L-a['z0'],-a['theta_rad'],a['kappa_um_inv'],a['y']) for a in axes]
        locations=[L-z for z in locations]
    for arm in axes[1:]:
        assert min(abs(at(arm,s)[0]-at(axes[0],s)[0]) for s in (0.,L))>22.
    return dict(family='cluster',board=a['board'],route=699,events=[int(a['event']),int(b['event'])],
       neighbors=[15,16],arclength_um=length,separation_um=d,nominal_separation_um=real_d,shift_um=shift,extension_um=extra,
       z_length_um=L,event_z_um=locations,axes=axes,dx=dx,dz=dz,pade=pade,x_half_um=(58 if label=='G' else 48)+pad,
       y_half_um=26+pad,offset_um=offset,reverse=reversed_path,source_hashes=[uid(a),uid(b)],physical=shift==0.)
def index_jobs(label,m,raw,pri):
    z1,z2=m['event_z_um'];L=m['z_length_um'];jobs=[]
    for j,z in enumerate([z1*.28,z1*1.72,z2-.72*(L-z2),z2+.72*(L-z2)]):
        a=m['axes'][0];b=m['axes'][1 if j<2 else 2]
        trace=[dict(x_um=at(q,z)[0],tilt=at(q,z)[1],height_um=q['y']) for q in (a,b)]
        x0,x1=[r['x_um'] for r in trace]
        assert 12<abs(x1-x0)<30
        lo=math.floor(min(x0,x1)-8);hi=math.ceil(max(x0,x1)+8)
        args=[*COMMON,'index_profile=1',f'domain_min={z:.11f}',f'domain_max={z:.11f}',
          'slice_display_mode=DISPLAY_CONTOURMAPXY','grid_size=0.05','grid_size_y=0.05',
          'boundary_min='+str(lo),'boundary_max='+str(hi),'boundary_min_y=-7','boundary_max_y=7']
        jobs.append(native('idx_'+label+str(j),raw,orig_bases(),dict(**m,requested_z_um=z,section=j,expected=trace),
             args,pri+j*.001,ram=95,index=True))
    return jobs
def release_basic():
    jobs=[];manifest=[]
    for label in LABELS:
        m=cluster(label)
        checks=index_jobs(label,m,deck(m,[True,True]),16.05)
        jobs+=checks;ids=[j['id'] for j in checks]
        cmd=after('ipf_'+label,['p8_index.py',label],['index.json'],16.06,ids)
        jobs.append(cmd)
        for i,bits in enumerate(([False,False],[True,False],[False,True],[True,True])):
            name='c'+label+'_m'+str(i)
            m1=dict(**m,active=bits,variant='m')
            j=native(name,deck(m1,bits),orig_bases(),m1,COMMON+['monitor_step_size=0.35'],16.8+i*.01,ram=150,deps=[cmd['id']])
            jobs.append(j);manifest.append(dict(job=j['id'],**m1))
        jobs.append(after('measure_'+label+'_m',['p8_cluster.py','c'+label+'_m'],['contrast.json','trace.csv.gz'],16.82,[j['id'] for j in jobs[-4:]]))
    table('cluster_m_inputs.csv',manifest)
    emit('02_cluster_m',jobs)
if __name__=='__main__':release_basic()

