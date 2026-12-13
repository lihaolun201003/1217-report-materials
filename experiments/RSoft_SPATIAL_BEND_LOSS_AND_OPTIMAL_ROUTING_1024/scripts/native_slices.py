"""Explicit native field-plane diagnostics for the two shape families."""
from xt_native import execute_aux
from study_jobs import selection
from postbeam import *
from beam import make
import re

def deck(seq,h=.25,dz=1.,lead=100.,pad=24.,spacing=25.,style='OUTPUT_AMPLITUDE_3D',mode='DISPLAY_CONTOURMAPXZ',**extra):
    x=make(seq,dx=h,dz=dz,lead=lead,pad=pad,slice_step=spacing,**extra)
    x=x.replace(b'slice_output_format = OUTPUT_AMPLITUDE',('slice_output_format = '+style).encode()).replace(b'DISPLAY_CONTOURMAPXZ',mode.encode())
    return x

def trial():
    seq=[[65.,1/15000,0.]]
    for a in ['OUTPUT_AMPLITUDE_3D','OUTPUT_AMP_PHASE_3D','OUTPUT_REAL_IMAG_3D']:
        for m in ['DISPLAY_CONTOURMAPXZ','DISPLAY_CONTOURMAPXY']:
            opt=dict(lead=10.,spacing=10.,style=a,mode=m)
            d,r=execute_aux('pilot',deck(seq,**opt),opt,args=['monitor_step_size=1'],label='slices')
            print(a,m,[i for i in r['outputs'] if ('_xz' in i or '_yz' in i or re.fullmatch(r'out\.\d+',i))][:8],flush=True)
            if (d/'out_xz.dat').exists() and (d/'out_yz.dat').exists():return
if __name__=='__main__' and '--test' in sys.argv:trial()


def settings_trial():
    opt=dict(lead=10.,spacing=10.,style='OUTPUT_AMPLITUDE_3D',mode='DISPLAY_CONTOURMAPXZ')
    raw=deck([[65.,1/15000,0]],**opt).decode().replace('slice_output_both = 1\n','')
    for name,options in [
        ('plain',[]),
        ('explicit',['slice_output_format=OUTPUT_AMPLITUDE_3D','slice_grid_size=0.25','slice_grid_size_y=0.25','slice_display_mode=DISPLAY_CONTOURMAPXZ']),
        ('composite',['composite_slice_format=OUTPUT_AMPLITUDE_3D','composite_slice_output_format=OUTPUT_AMPLITUDE_3D','composite_output_format=OUTPUT_AMPLITUDE_3D']),
        ('save',['slice_output=1','slice_output_mode=1','slice_output_format=OUTPUT_AMPLITUDE','save_slices=1','slice_output_both=1']),
        ('individual',['individual_slice_format=OUTPUT_AMP_PHASE_3D','individual_slice_output_format=OUTPUT_AMP_PHASE_3D','slice_output_individual=1'])]:
        d,r=execute_aux('config_'+name,raw.encode(),opt,args=options+['monitor_step_size=1'],label='slices')
        files=[i for i in r['outputs'] if ('_xz' in i or '_yz' in i or re.fullmatch(r'out\.\d+',i))]
        print(name,files[:8],flush=True)
        if files:break
if __name__=='__main__' and '--settings' in sys.argv:settings_trial()


def xy_trial():
    for m in ['DISPLAY_CONTOURMAPXY','DISPLAY_CONTOURMAPXZ']:
        for a in ['OUTPUT_AMP_PHASE_3D','OUTPUT_AMPLITUDE_3D']:
            opt=dict(mode=m,style=a,lead=10.,spacing=10.)
            raw=deck([[65.,1/15000,0]],**opt).decode().replace('slice_output_both = 1\n','')
            d,r=execute_aux('xy_check',raw.encode(),opt,args=['slice_output_individual=1','slice_output_composite=1','monitor_step_size=1'],label='slices')
            files=[i for i in r['outputs'] if ('_xz' in i or '_yz' in i or re.fullmatch(r'out\.\d+',i))]
            print(a,m,files[:12],flush=True)
            if (d/'out.001').exists():
                f=d/'out.001'
                with f.open() as fp:print(f.stat().st_size,[fp.readline()[:60] for _ in range(3)],flush=True)
if __name__=='__main__' and '--xy' in sys.argv:xy_trial()


def field_trial():
    for form in ['OUTPUT_AMP_PHASE_3D','OUTPUT_AMPLITUDE_3D','OUTPUT_AMP_PHASE']:
        opt=dict(mode='DISPLAY_CONTOURMAPXY',style='OUTPUT_AMP_PHASE_3D',lead=10.,spacing=10.)
        raw=deck([[65.,1/15000,0]],**opt).decode().replace('slice_output_both = 1\n','')
        d,r=execute_aux('format_check',raw.encode(),opt,args=['slice_output_individual='+form,'monitor_step_size=1'],label='slices')
        f=d/'out.001'
        if f.is_file():
            with f.open() as fp:print(form,f.stat().st_size,[fp.readline()[:60] for _ in range(3)],flush=True)
            if f.stat().st_size>850000:break
        else:print(form,r['errors'],flush=True)
if __name__=='__main__' and '--field' in sys.argv:field_trial()


def profiles():
    from native_queue import job,CONFIGS
    from field import vertical
    CONFIGS['direct22']=dict(dx=.25,dz=1.,pad=24,order=2,pade_form='PADE_DIRECT',slice_step=40.)
    db,core=selection()
    occ=cread(ROOT/'01_geometry_extraction'/'occurrences.csv')
    ids=[*core[:3],*[a['id'] for a in occ if a['board']=='Z1778' and a['route_id'] in ['117','593']]]
    group={'V50':vertical(50),**{k:db[k]['sequence'] for k in ids}}
    L=max(math.ceil(sum(v[0] for v in seq)) for seq in group.values())+1
    def create(h,seq,ref=False,frames=False):
        args=['slice_output_individual=OUTPUT_AMP_PHASE_3D'] if frames else []
        a=job(h,seq,'direct22',ref=ref,kind='reference' if ref else 'prop_profile',args=args)
        if frames:
            a['design']=a['design'].replace('DISPLAY_CONTOURMAPXZ','DISPLAY_CONTOURMAPXY').replace('slice_output_format = OUTPUT_NONE','slice_output_format = OUTPUT_AMP_PHASE_3D').replace('slice_output_both = 1\n','')
            a['expected']+=['out.000','out.001']
        return a
    return [create('Ashort',[[1750.,0.,0.]],True),create('V50',group.pop('V50'),frames=True),
            create('A',[[L,0,0]],True),*[create(h,seq,frames=h in core[:3]) for h,seq in group.items()]]

def collect_profiles():
    from native_queue import complete
    dest=ME/'native_planes'
    dest.mkdir(exist_ok=True,parents=True)
    records=[]
    for a in profiles():
        if 'out.001' not in a['expected']:continue
        d=complete(a)
        if not d:continue
        m=read_monitor(d)
        snaps=sorted([x for x in d.glob('out.*') if x.suffix.lstrip('.').isdigit()],key=lambda f:int(f.suffix[1:]))
        meta=jread(d/'execution.json')
        assert len(snaps)>=int(m[-1,0]/40)
        edges=np.cumsum([100]+[u[0] for u in a['sequence']])
        frames=[];full=[];profile=[];axes=[];errors=[]
        idx=np.unique(np.minimum(len(snaps)-1,np.round(np.r_[edges,(edges[1:]+edges[:-1])/2]/40.).astype(int)))
        for j,f in enumerate(snaps):
            assert sha(f)==meta['outputs'][f.name]
            x,y,w,z=read_field(f)
            assert abs(z-j*40)<.01
            k=np.searchsorted(m[:,0],z)
            assert abs(m[k,0]-z)<.01 and np.isfinite(w).all()
            proj,area,dev=ortho_projector(tuple(x),tuple(y))
            heat=abs(w)**2
            p=abs(proj@w.ravel())**2
            norm=heat.sum()*area
            er=db([p[0],p.sum()],m[k,[1,1]]+np.r_[0.,m[k,3]+m[k,4]])-db(norm,m[k,2])
            errors.append(er)
            if j in idx:full.append(w.astype('complex64'))
            frames.append(np.stack([heat[len(y)//2],heat[:,len(x)//2]]))
            profile.append(np.stack([heat.sum(0),heat.sum(1)])*math.sqrt(area))
            axes.append(z)
        assert max(np.max(abs(np.array(errors))),0)<.005
        np.savez_compressed(dest/(a['name']+'.npz'),s_um=axes,x_um=x,y_um=y,relative_intensity_xz_yz=frames,
            integrated_x_y=profile,complex_station_indices=idx,field=full,edges_um=edges,normalized_projection_errors_db=errors)
        records.append(dict(id=a['name'],native_planes=len(snaps),station_min_um=axes[0],station_max_um=axes[-1],
                 spacing_um=40,stored_complex_planes=len(idx),max_abs_projection_error_db=np.max(abs(np.array(errors))),
                 raw_folder=d.relative_to(S).as_posix(),ref_solver='3D BeamPROP ADI Pade (2,2)'))
        print(records[-1],flush=True)
    if records:cwrite(dest/'station_check.csv',records)

if __name__=='__main__' and '--run' in sys.argv:
    from native_controls import serial
    serial(profiles(),'beam_direct_mode',slot=13,solver_cap=11)
if __name__=='__main__' and '--collect' in sys.argv:collect_profiles()

