"""One-variable source phase tests. Reuse the existing full-field postprocessor."""
from p1h_yaw_launch import *
import p1h_yaw as yy
TAGS=['y4518r225','y9024r450']
def prepare():
    registered=load_jobs()
    all_designs={js.get('physical_input_key'):k for k,(state,js)in registered.items()}
    specs=[];record=[]
    for i,tag in enumerate(TAGS):
        fresh='c'+tag[1:]
        postid='p1h_comp_read_'+fresh
        deps=[]
        for j,suffix in enumerate(('c','a')):
            k='p1h_'+tag+suffix
            old=registered[k][1];assert registered[k][0]=='COMPLETED'
            d=ROOT/old['cwd'];m=jread(d/'meta.json')
            assert sha(d/'design.ind')==m['declared_ind_sha256']
            raw=(d/'design.ind').read_text();dt=pp.timestep(d)
            assert m['physical_key']==old['physical_input_key']
            theta=m['yaw_deg'];adjust=estimate(m['h'],dt,theta)
            phi=adjust['phase_comp_launch_angle_deg']
            body,n=re.subn(r'(?m)^([ \t]*launch_angle = )[-\d.]+$',lambda w:w.group(1)+format(phi,'.12f'),raw)
            assert n==2
            assert re.sub(r'(?m)^([ \t]*launch_angle = )[-\d.]+$','',body)==re.sub(r'(?m)^([ \t]*launch_angle = )[-\d.]+$','',raw)
            assert 'fdtd_launch_direction = 3'in body and body.count('launch_tilt = 1')==2
            assert monitor_names(raw)==monitor_names(body)
            newsha=sha(body.encode());uid_new=uid(dict(engine='FullWAVE2026',design=newsha,aux=m['mode_files_sha256'],cmd=old['cmd']))
            tgt=Y/'runs'/(fresh+suffix);k2='p1h_'+fresh+suffix
            assert uid_new not in all_designs or all_designs[uid_new]==k2
            deps.append(k2)
            m.update(id=k2,physical_key=uid_new,declared_ind_sha256=newsha,registered_case=m['registered_case']+'_phase_tilt',
                     kind='tilt_test',phase_source_angle_deg=phi,matched_reference=k,reference_sha=sha(d/'design.ind'))
            yy.create(tgt,body,m)
            assert sha(tgt/'design.ind')==newsha
            pr=round(11.43+.02*i+.01*j,2)
            spec=dict(old,id=k2,cwd=tgt.relative_to(ROOT).as_posix(),ram=max(640,old['ram']),
                 physical_input_key=uid_new,priority=pr)
            specs.append(spec)
            record.append(dict(id=k2,baseline=k,post_id=postid,role=m['role'],h=m['h'],dt=dt,yaw_before_deg=theta,
                  phase_driver_after_deg=phi,nominal_beam_axis_deg=theta,transverse_phase_model_before=adjust['P1_slope_theory'],
                  group_walkoff_before_deg=adjust['group_walkoff_deg'],group_walkoff_after_deg=adjust['phase_comp_group_walkoff_deg'],
                  reference_sha=m['reference_sha'],compensated_sha=newsha,identical_except_target=True,
                  role_direction='fdtd_launch_direction=3; GL source tilt on; physical arm and monitor directions held',
                  priority=pr,cwd=spec['cwd'],trigger='launch-angle sensitivity check only'))
        out=Y/'read'/fresh;out.mkdir(parents=True,exist_ok=True)
        specs.append(dict(id=postid,lane='post',cmd=['python','-B','../../../../p1h_yaw_measure.py',fresh],
          cwd=out.relative_to(ROOT).as_posix(),expects=['analysis.json','port_values.csv','paired.csv','scalar.csv'],
          priority=11.47,ram=570,threads=1,timeout=1800,group='p1h_yaw_read',limit=1,deps=deps))
    output(Y/'compensation_inputs_4.csv',record)
    if '--register'in sys.argv:yy.emit('p1h_compensate',specs)
    print([(v['id'],v['priority'])for v in specs])
if __name__=='__main__':prepare()

