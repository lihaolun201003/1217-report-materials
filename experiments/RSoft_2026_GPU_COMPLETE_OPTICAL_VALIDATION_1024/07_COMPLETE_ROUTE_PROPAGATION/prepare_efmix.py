"""Freeze complex launch and matched native tests of the predicted F/E rank change."""
from pathlib import Path
import sys,math
B=Path(__file__).resolve().parent
sys.path.insert(0,str(B.parent/'06_SPATIAL_BEND_CONVERGENCE'))
from bpm_plan import *
from prepare_kbar import frozen
from datetime import datetime,timezone
from pose_extrema import direct
import prepare_phase118 as prep
from verify_migration import pb
G=B/'modal_pose';D=G/'native'
L='ed6a9b71b240';H='80703a2e93ce'
def lock():
    D.mkdir(parents=True,exist_ok=True)
    f=D/'protocol.json'
    if f.is_file():
        q=jread(f);assert q['source']==sha(Path(__file__))
        return q
    panel=jread(G/'plan.json');d=G/'batch00'
    task=jread(d/'task.json')
    assert task['state']=='COMPLETED' and task['outputs']['operators.npz']==sha(d/'operators.npz')
    assert jread(d/'input.json')['anchor']==sha(G/'plan.json')
    assert sha(P/'pose_extrema.py')==jread(d/'input.json')['extrema']
    prep.D=D
    launch={};pred=[];fields={}
    for tag,ph,t in [('minus',-90.,.01),('plus',90.,.01),('pure',0.,0.)]:
        state=dict(tier='Y_'+tag,relative_phase_x_deg=0.,relative_phase_y_deg=ph,
                 fund=1.-t,oddX=0.,oddY=t,z_um=0.)
        target=np.array([math.sqrt(1.-t),0.,math.sqrt(t)*np.exp(1j*np.deg2rad(ph))],complex)
        if t:
            file,g=prep.synth(state,state,tag)
            assert g['incident_sha256']==sha(file)
        else:file=BASIS/'basis0.dat';g=dict(incident_sha256=sha(file),target_phase_y_deg=None)
        x,y,w,z=pb.read_field(file)
        projector,area,dev=pb.ortho_projector(tuple(x),tuple(y));a=projector@w.ravel()
        a=a*np.exp(-1j*np.angle(a[0]))
        assert np.linalg.norm(a-target)<2.e-6,(a,target)
        if t:assert abs(abs(a[2])**2-.01)<1.e-7 and abs(deg(a)-ph)<1.e-5
        launch[tag]=dict(**g,vector=[[float(e.real),float(e.imag)] for e in target],phase_y_deg=ph,odd_fraction=t,
             observed_real=a.real.tolist(),observed_imag=a.imag.tolist(),build_norm_gap=float(np.linalg.norm(target-a)),
             source=file.relative_to(R).as_posix())
        fields[tag]=target
    with np.load(d/'operators.npz',allow_pickle=False) as states:
        for pair in (L,H):
            case=panel['labels'][pair]
            assert case['dual_local'] and case['height_um'] in (200,250)
            for model in ('h28w','s28w'):
                for sc in ('fund','guided'):
                    for tag in ('pure','minus','plus'):
                        if pair==H and tag=='plus':continue
                        bundle={}
                        for family in 'EF':
                            g=case['arms'][family]
                            bundle[family]=(*states[g['name']+'_'+model],g['length_mm'])
                        E,F=[direct(bundle[k],sc,fields[tag]) for k in 'EF']
                        assert (F-E<-.005) if tag=='minus' else (F-E>.005)
                        pred.append(dict(pair=pair,method=model,scope=sc,launch=tag,odd_fraction=launch[tag]['odd_fraction'],
                            phase_y_deg=launch[tag]['phase_y_deg'],E_total_db=E,F_total_db=F,F_minus_E_total_db=F-E,
                            predicted='F_lower' if F<E else 'E_lower',input_sha=launch[tag]['incident_sha256'],
                            matrix_sha=task['outputs']['operators.npz']))
    cwrite(D/'predictions.csv',pred)
    meta=dict(created_utc=datetime.now(timezone.utc).isoformat(),source=sha(Path(__file__)),parent=sha(G/'plan.json'),
         predictions_sha=sha(D/'predictions.csv'),matrix=task['outputs']['operators.npz'],
         coherent_sum=sha(B/'prepare_phase118.py'),projection=sha(V/'scripts/postbeam.py'),
         selection='After first eight modal-pair tests. Choose a 5 deg pair measured at pure M and a 10 deg pair with larger predicted effect, both dual-local feasible. Only new mixed runs are blind.',
         tests=dict(minus=[L,H],plus=[L]),launch=launch,profiles=BH,
         phase_definition='Arg(a_oddY/a_fund) at z=0, 100 um prior to the device. exp(+i phase) with the stored normalized modal file convention. X odd absent. Additional port stubs within an arm are included in that arm.',
         ruler='identical incident bytes, basis, scalar setting, native grid, solver release; row-by-row aligned right through the measurement plane',
         threshold_db=.005,input_power_tolerance=.0001,input_phase_deg=.5,model_to_native_difference_db=.005,
         scope='Matched straight relative excess and total with 0.005 dB/mm excluding both launch/receive leads. No actual routed-history substitution.')
    frozen(f,meta);return meta
def deg(a):return float(np.angle(a[2]/a[0],deg=True))
def prepare():
    q=lock();panel=jread(G/'plan.json')
    assert sha(G/'plan.json')==q['parent'] and sha(D/'predictions.csv')==q['predictions_sha']
    sets=[];seen=set();index=[]
    for tier,first in [('M',11.118),('F',30.63),('U',35.63)]:
        jobs=[]
        for tag in ('minus','plus'):
            src=q['launch'][tag];field=R/src['source']
            assert sha(field)==src['incident_sha256']
            pairs=q['tests'][tag]
            name=tier+'_'+tag+'_A'
            length=math.ceil(max(a['length_mm'] for v in pairs for k,a in panel['labels'][v]['arms'].items() if k in 'EF')*1000+10)
            seq=[[float(length),0.,0.]]
            for pair,family in [(None,'A')]+[(g,arm) for g in pairs for arm in 'EF']:
                ref=pair is None
                if ref:
                    raw=frame(name,seq,tier,True)
                    mark='efmix_'+tier+'_'+tag+'_A'
                    component=None;pure=None
                else:
                    arm=panel['labels'][pair]['arms'][family]
                    seq=arm['sequence'];component=arm['name']
                    mark='efmix_'+tier+'_'+tag+'_'+component;name=tier+'_'+tag+'_'+component
                    raw=frame(component,seq,tier,False)
                    if tier=='M':
                        original=B/'jobs'/('sweep_'+component+'_M');origa=jread(original/'case.json')
                        assert raw['design']==(original/'design.ind').read_text(encoding='ascii')
                        pure=origa['id']
                    else:pure='bpm_efpure_'+tier+'_'+component
                assert raw['design'].count('launch_file = basis0.dat')==1
                base_hash=digest(raw['design'])
                raw['design']=raw['design'].replace('launch_file = basis0.dat','launch_file = incident.dat')
                info=dict(**src,trial=tag,pair=pair,family=family,component_id=component,pure_job=pure,
                       unchanged_deck_sha=base_hash,protocol_sha=sha(D/'protocol.json'))
                priority=first+.0001*len(jobs)
                task=normal_case(B,'efmix',name,tier,seq,priority,mark=mark,as_ref=ref,
                         refid=None if ref else reference,details=info,raw=raw,addfiles={'incident.dat':field})
                if ref:
                    reference=task['id'];guide_length=raw['settings']['length_um']
                else:
                    task['deps']=[reference];assert guide_length>raw['settings']['length_um']
                task.update(group='efmix',limit=1)
                part=R/task['cwd'];fingerprint=(sha(part/'design.ind'),sha(part/'incident.dat'))
                assert fingerprint not in seen;seen.add(fingerprint)
                jobs.append(task)
                index.append(dict(id=task['id'],grid=tier,pair=pair,family=family,launch=tag,reference=reference,
                   pure_job=pure,protocol_sha=info['protocol_sha'],input_sha=fingerprint[1],deck_sha=fingerprint[0],
                   unmodified_deck_sha=base_hash,directory=task['cwd'],nominal_um=raw['settings']['length_um']))
        if tier!='M':
            for pair in (L,H):
                for family in 'EF':
                    a=panel['labels'][pair]['arms'][family];name=a['name']
                    prior=[r for r in cread(B/'equal_pose_coverage.csv') if r['pair']==pair and r['grid']==tier]
                    assert not prior
                    ruler='bpm_ruler_local_'+tier
                    assert jread(P/'jobs'/ruler[4:]/'case.json')['settings']['length_um']>a['length_mm']*1e3+200
                    task=normal_case(B,'efpure',name,tier,a['sequence'],first-.0003,mark='efpure_'+tier+'_'+name,
                           refid=ruler,details=dict(pair=pair,family=family,protocol_sha=sha(D/'protocol.json')))
                    task.update(group='efmix',limit=1,deps=[ruler]);jobs.append(task)
        assert len(jobs)==(8 if tier=='M' else 12)
        sets.append((tier,jobs))
    cwrite(D/'native_jobs.csv',index)
    for tier,jobs in sets:
        stem='79_efmix_'+tier;archive_panel(B,stem,jobs)
        f=B/(stem+'.pending.jsonl')
        if '--activate' in sys.argv and f.is_file():f.replace(B/(stem+'.queue.jsonl'))
if __name__=='__main__':prepare()
