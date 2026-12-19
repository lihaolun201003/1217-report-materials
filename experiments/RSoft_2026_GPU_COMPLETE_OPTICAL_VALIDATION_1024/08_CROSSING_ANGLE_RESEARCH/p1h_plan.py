"""P7 continuation of the historical P1, P2 and Phase 5 H controls.
Only writes local inputs and a manifest. All native calls are launched by 17_AUTOMATION.
"""
from pathlib import Path
import os,sys,shutil
A=Path(__file__).resolve().parent;X=A/'reconstructed';ROOT=A.parent
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[name]='1'
sys.path.insert(0,str(X))
from control_aliases import HEADER,fields,group,digest
from rebuild import table,write,put,sizing
from audit_common import *
J=X/'p1h';SCHEDULE=A/'p1h.queue.jsonl'
# Groups 5, 10, 20, 30 and 40 have old native references for all six choices.
# 15 had only one, so five additional 2026 controls are derived from its own deck.
ANGLES=(5.,10.,15.,20.,30.,40.)
SETTINGS=((.25,.35),(.175,.35),(.125,.35),(.25,.125),(.1,.125),(.0875,.125))
ANCHORS=(7.5,12.5,25.,35.,5.153763)
def with_mesh(raw,h,z):
    for k,u in [('grid_size',h),('grid_size_y',h),('step_size',z)]:
        raw,n=re.subn(rb'(?m)^'+k.encode()+rb' = [0-9.]+(?=\r?$)',(k+' = '+format(u,'g')).encode(),raw)
        assert n==1
    return raw
def prep_p2(registry):
    p2=list(rows(C/'02_beamprop_angle_sweep/p2_queue.csv'))
    assert len(p2)==243
    old={}
    for n,t in enumerate(p2,2):
        if (float(t['pad_um']),int(t['pade_order']),t['boundary'],float(t['grid_shift_fraction_xy']))!=(24.,2,'BC_STBC',0.):continue
        key=(float(t['angle_deg']),float(t['grid_um']),float(t['step_um']))
        old.setdefault(key,[]).append(t['stage']+':row'+str(n))
    sets=[(a,h,z)for a in ANGLES for h,z in SETTINGS]+[(a,*SETTINGS[0])for a in ANCHORS]+[(7.5,.175,.35),(7.5,.125,.35)]
    result=[]
    for a,h,z in sets:
        cid=f'P2_a{a:g}_g{h:g}_z{z:g}'
        oldids=old.get((a,h,z),[]);assert oldids or a==15 and (h,z)!=(.25,.35)
        for role in ('control','pair'):
            base=registry['P2',old[(a,*SETTINGS[0])][0],role]
            raw=with_mesh(Path(base['path']).read_bytes(),h,z)
            stored=[registry['P2',k,role]for k in oldids]
            if stored:
                assert all(sha(raw)==t['design_sha256']for t in stored),(a,h,z,role)
                ctrl=stored[0]
                assert len({t['older_monitor_sha256']for t in stored})==1
            else:ctrl=base
            fn='p1h_input/'+sha(raw)+'.ind';put(fn,raw,True)
            zinfo=sizing(raw,a,'beamprop')
            assert abs(zinfo['projected_normal_width_um']-7)<1e-8
            aux=ctrl['auxiliary_set_sha256'];k=group('beamprop',sha(raw),aux,4.)
            if stored:assert k==ctrl['input_group']
            result.append(dict(case_id=cid,angle_deg=a,grid_um=h,role=role,engine='beamprop',relative_ind=fn,sha256=sha(raw),
                auxiliary_set_sha256=aux,scope='historical_pair'if stored else 'new_15deg_step_or_grid_control',source_roles=oldids,
                baseline_design=base['path'],legacy_monitor_sha=ctrl['older_monitor_sha256'] if stored else None,
                raw_dir=str(Path(ctrl['path']).parent)if stored else None,monitor_step_arg=['monitor_step_size=4'],**zinfo))
    return result
def build():
    registry={(r['series'],r['case_id'],r['role']):r for r in rows(X/'input_reuse_all.csv')}
    groups={};refs=[];pairs={};jobs=[];checks=[];cache={}
    def choose(r,series):
        a=float(r['angle_deg']);h=float(r['grid_um']);eng=r.get('engine','fullwave')
        if series=='P1':
            if r['stage']=='baseline_2p5':return 17.6 if a==40 else 19.55
            if a in (59,61,64) and h==.18:return 19.8
            if a in (41,42,43,44,46,47,73,74,76,77,88,89):return 20.5
            return 32.1 if h==.24 else 34.1
        if series=='H':
            if eng=='beamprop':return 19.5 if a in (7.5,12.5,25)else 20.2
            if abs(a-64.32071138054314)<1e-9:return 16.35 if r['scope']!='diagnostic_auto_dt' else 18.6
            if a==90.:return 17.1
            if a in (40.,45.,60.,75.):return 19.9
            return 32.05
        if series=='P2':
            if h==.25 and float(r['dz_um'])==.35:return 19.4 if a in ANGLES else 26.6
            if a==15:return 21.5
            return 34.5 if h>=.125 else 38.2
    auxset={}
    for family,source in [('H',cread(X/'H_roles_102.csv')),('P1',cread(X/'P1_pending_172_roles.csv')),('P2',prep_p2(registry))]:
        for rownum,r in enumerate(source):
            eng=r.get('engine','fullwave');fw=eng=='fullwave';role=r['role'];cid=r['case_id'];a=float(r['angle_deg'])
            step=None if fw else 4.
            src=X/r['relative_ind'];raw=src.read_bytes();assert sha(raw)==r['sha256']
            lib=(X/'decks/beamprop')if family=='P2' else src.parent
            if lib not in cache:cache[lib]=fields(lib)
            aux,n=cache[lib];assert r['auxiliary_set_sha256']==aux and n==(6 if family=='H'and fw else 36 if fw else 3)
            k=group(eng,sha(raw),aux,step)
            if family!='P2':assert registry[family,cid,role]['input_group']==k
            if family=='H':assert json.loads(r['monitor_step_arg'])==([]if fw else ['monitor_step_size=4'])
            if fw:
                assert not re.search(rb'(?m)^\s*fdtd_(gpu|float)\s*=',raw)
                data=HEADER+raw
            else:data=raw
            code=groups.get(k)or 'p1h_'+('f'if fw else'b')+'_'+k[:15]
            pairs.setdefault((family,cid),dict(family=family,case_id=cid,angle_deg=a,grid_um=float(r['grid_um']),
                    engine=eng,scope=r.get('scope',r.get('class_at_close')),source_roles=r.get('source_roles',[])))
            pairs[family,cid][role]=code
            alias=k in groups
            scope=r.get('scope',r.get('class_at_close'))
            m=dict(**r)
            m.update(family=family,engine=eng,task=code,group_input=k,monitor_step_size=step,scope=scope,alias=alias,
                 intended_design_sha256=sha(data),precision='single' if fw else 'native_default',modes=n,relative_mode_set=lib.relative_to(X).as_posix())
            refs.append(m)
            if alias:continue
            groups[k]=code;folder=J/code
            put(f'p1h/{code}/design.ind',data,True)
            for p in sorted(lib.glob('*.m??'if fw else'basis*.dat')):
                target=folder/p.name
                if not target.exists():
                    try:os.link(p,target)
                    except OSError:shutil.copyfile(p,target)
            assert fields(folder)==(aux,n)
            put(f'p1h/{code}/meta.json',json.dumps(m,ensure_ascii=False,indent=2,allow_nan=False)+'\n',True)
            npts=int(r['cells'])
            ram=int(r['ram_mib']);vram=int(r['vram_mib'])
            if fw:
                ram=max(ram,math.ceil(135+npts*75/2**20));vram=max(vram,math.ceil(240+npts*91/2**20))
            assert vram<=7050 and ram<=5550
            job=dict(id=code,lane='gpu'if fw else'cpu',cmd=['fullwave.exe' if fw else 'bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1']+([] if fw else ['monitor_step_size=4']),
                  cwd=folder.relative_to(ROOT).as_posix(),expects=['log.txt','out.txt','out.tmn']if fw else['log.txt','out.mon','out.fld'],
                  priority=round(choose(r,family)+rownum*.0003,5),threads=1,native_threads=1,profile='home',ram=ram,vram=vram,
                  timeout=32000 if fw else 4800,deps=[],physical_input_key=k,precision_requested='single'if fw else'default',
                  group='p1h_gpu'if fw else'p1h_bp',limit=4 if fw else 2)
            if fw:job['gpu_limit']=2 if npts>7e6 else 4
            jobs.append(job)
            checks.append(dict(id=code,family=family,case_id=cid,role=role,input_group=k,original_design_sha256=sha(raw),
                    auxiliary_set_sha256=aux,n_mode_files=n,design_2026_sha256=sha(data),engine=eng,monitor_step_size=step,
                    cwd=job['cwd'],priority=job['priority'],ram_mib=ram,vram_mib=vram))
    assert len(set(j['id']for j in jobs))==len(jobs)==335
    assert len(pairs)==180 and all(t.get('control')and t.get('pair') for t in pairs.values())
    table('p1h_input_references.csv',refs);table('p1h_pairs.csv',list(pairs.values()));table('p1h_native_plan.csv',checks)
    report=dict(pairs=Counter(t['family']for t in pairs.values()),states=Counter(t['scope']for t in pairs.values()),
      native_inputs=Counter(t['family']for t in checks),jobs=Counter(j['lane']for j in jobs),max_ram=max(t['ram']for t in jobs),
      max_vram=max(t['vram']for t in jobs),aliases=len(refs)-len(jobs),
      method='H preserves the original six field files and dt controls. P1 uses the historical 36-file orthogonal set. H and P2 BeamPROP use monitor_step_size=4. References with the same original input, complete mode-file set and monitor options are shared. P2 angle 15 adds five grid and step controls with all other bytes held fixed. No equality of results across versions is assumed.')
    write('P1H_PLAN.json',report)
    data=''.join(json.dumps(j,ensure_ascii=False,separators=(',',':'))+'\n' for j in jobs).encode('utf-8')
    print(report)
    if '--register'in sys.argv:
        if SCHEDULE.exists():assert SCHEDULE.read_bytes()==data
        else:
            temp=SCHEDULE.with_suffix('.tmp');temp.write_bytes(data);temp.replace(SCHEDULE)
if __name__=='__main__':build()
