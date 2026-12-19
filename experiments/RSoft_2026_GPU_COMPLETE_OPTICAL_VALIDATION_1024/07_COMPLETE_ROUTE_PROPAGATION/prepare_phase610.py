"""Cross the measured modal states and terminal geometries of three #610 routes.
Replay is limited to retained modal coefficients, keeping the omitted part visible.
No native solver runs in this driver.
"""
from pathlib import Path
import sys
B=Path(__file__).resolve().parent
sys.path.insert(0,str(B.parent/'06_SPATIAL_BEND_CONVERGENCE'))
from bpm_plan import *
from verify_migration import readmon,pb
import prepare_phase118 as prep
base=B/'phase610'
def wrap(x):return float((x+180)%360-180)
def pick(q):
    d=R/q['path'];a=jread(d/'case.json');seq=a['sequence']
    assert a['id']==q['id'] and a['tier']==q['tier'] and a['details']['route_id']==610
    assert sha(d/'out.mon')==q['monitor_sha256'] and sha(d/'out.fld')==q['field_sha256']
    assert a['basis_sha256']==BH and q['status']=='PARTIALLY_VALIDATED'
    assert seq[-4][1:]==seq[-1][1:]==[0.,0.] and seq[-4][0]>100.
    assert [v['kind'] for v in a['details']['analytic'][-3:]]==['vertical_arc','vertical_arc','line3']
    edge=100+sum(v[0] for v in seq[:-3]);cut=math.floor(edge-100.)
    assert 100<=edge-cut<101 and abs(edge-100.-1e3*a['details']['analytic'][-3]['s0_mm'])<1.e-7
    f=readmon(d/'out.mon');u=f[np.searchsorted(f[:,0],cut)]
    assert abs(u[0]-cut)<1.e-8 and len(u)==8
    x,y,field,z=pb.read_field(d/'out.fld')
    pr,area,dev=pb.ortho_projector(tuple(x),tuple(y));amp=pr@field.ravel()
    dx,dy=[wrap(np.angle(amp[i]/amp[0],deg=True)-(f[-1,5+i]-f[-1,5])) for i in (1,2)]
    assert max(abs(dx),abs(dy))<.5
    guide=u[1]+u[3]+u[4]
    assert min(u[1:5])>0 and abs(u[2]-guide)<.0005
    t=dict(tier=q['board'],grid=q['tier'],source=q['id'],source_cwd=q['path'],monitor_sha256=q['monitor_sha256'],
        field_sha256=q['field_sha256'],geometry=a['details']['route_sha256'],z_um=cut,edge_um=edge,lead_um=edge-cut,
        window=float(u[2]),fund=float(u[1]),oddX=float(u[3]),oddY=float(u[4]),guided=float(guide),
        omitted_window=float(u[2]-guide),relative_phase_x_deg=wrap(u[6]-u[5]),relative_phase_y_deg=wrap(u[7]-u[5]),
        end_phase_x_error_deg=dx,end_phase_y_error_deg=dy,final_fund=float(f[-1,1]),final_oddX=float(f[-1,3]),
        final_oddY=float(f[-1,4]),final_window=float(f[-1,2]),final_guided=float(f[-1,1]+f[-1,3]+f[-1,4]),
        final_z_um=float(f[-1,0]),profile_um=a['settings']['length_um'])
    return t,seq[-3:]
def prepare(t='M'):
    assert t in ('M','F','U')
    d=base/t;d.mkdir(parents=True,exist_ok=True)
    prep.D=d
    if (B/f'70_tail610_{t}.queue.jsonl').exists():return
    source={q['board']:q for q in cread(P/'native_2026.csv') if q['group']=='whole' and q['route_id']=='610' and q['tier']==t}
    if t=='U':source['O0']=dict(source['Z1778'],board='O0')
    states={};tails={};labels=['O0','O1','O2']
    for b in labels:states[b],tails[b]=pick(source[b])
    cwrite(d/'source.csv',states.values())
    tasks=[];rows=[];keys=set()
    for i,h in enumerate(labels):
        state=states[h];lead=state['lead_um']
        path,meta=prep.synth(state,state,h)
        meta['target_oddX']=state['oddX']/state['guided']
        assert abs(meta['target_oddY']-state['oddY']/state['guided'])<1.e-7
        for k,label in enumerate(['A',h]+[y for y in labels if y!=h]):
            ref=label=='A'
            name=h+'_'+label
            if ref:seq=[[4000.,0.,0.]]
            else:
                seq=[v[:] for v in tails[label]]
                seq[-1][0]+=100-lead
            raw=sj.job(name,seq,t,ref=ref,options=dict(CC[t],lead=lead))
            assert raw['design'].count('launch_file = basis0.dat')==1
            raw['design']=raw['design'].replace('launch_file = basis0.dat','launch_file = incident.dat')
            if ref:ruler=raw['settings']['length_um']
            else:
                assert ruler>raw['settings']['length_um']
                if label==h:
                    err=raw['settings']['length_um']+state['z_um']-state['profile_um']
                    assert abs(err)<1.e-8
            key=(sha(path),digest(raw['design']))
            assert key not in keys;keys.add(key)
            info=dict(route_id=610,board=h,geometry_label=label,trial=name,input_history=h,
                output_lead_um=100.,source_monitor=state['monitor_sha256'],source_route=state['geometry'],
                target_route=states[label]['geometry'] if not ref else None,**meta)
            priority=27.3+.02*i+.001*k if t=='M' else 40.25+.02*i+.001*k
            job=normal_case(B,'transfer610',name,t,seq,priority,as_ref=ref,raw=raw,
                  refid=None if ref else rid,details=info,addfiles={'incident.dat':path})
            if ref:rid=job['id']
            job.update(group='transfer610',limit=1)
            tasks.append(job);rows.append(dict(id=job['id'],grid=t,incident=h,terminal=label,nominal_um=raw['settings']['length_um'],
                  launch_to_bend_um=lead,full_source_z=state['z_um'],output_lead_um=100.,incident_sha=sha(path),
                  design_sha=digest(raw['design']),source_monitor=state['monitor_sha256']))
    cwrite(d/'panel.csv',rows)
    jwrite(d/'protocol.json',dict(source=sha(d/'source.csv'),panel=sha(d/'panel.csv'),builder=sha(Path(__file__)),
              synthesis=sha(B/'prepare_phase118.py'),diagonal_replay_db=.005,amplitude_abs_floor=1e-7,odd_power_rel=.01,
              phase_gate_deg=.5,scope='3 retained modes only; history and terminal geometry are crossed independently; no route substitution'))
    stem=f'70_tail610_{t}'
    archive_panel(B,stem,tasks)
    if '--activate' in sys.argv:(B/(stem+'.pending.jsonl')).replace(B/(stem+'.queue.jsonl'))
if __name__=='__main__':prepare(sys.argv[1])
