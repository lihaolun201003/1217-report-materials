"""Recover the single preflight-withheld Phase 5 K quartet with the user's 2026 compute budget.
Reconstruct the archived pilot byte-for-byte before generating the planned base resolution.
"""
from p8_common import *
from p8_measure import db,case_values,contrast
K=P/'K_multiple_crossing'
P3=P.parent/'RSoft_OPTICAL_VALIDATION_PHASE3/scripts'
LABELS=['R0','A','B','AB']
def source_geometry():
    import ast,itertools,numpy as np
    sys.path.insert(0,str(J))
    import geometry_j
    space=dict(J=J,np=np,math=math,itertools=itertools,csv=csv,json=json,re=re)
    # Only geometry / deck builders. Historical queue entry points are never imported or run.
    provenance={}
    for file,names in [
        (P3/'run_rsoft.py',{'render','segment','base','arc','bpm_design','WAVELENGTH','NCLAD','DELTA','CORE','RADIUS'}),
        (P3/'convergence_runs.py',{'symbols'}),
        (K/'build_k.py',{'inventory','arm','pose','clipped','branch_endpoint','family','make_deck','FAMILIES','CONFIGS'})]:
        provenance[file.name]=sha(file)
        tree=ast.parse(file.read_text(encoding='utf-8-sig'))
        tree.body=[s for s in tree.body if (isinstance(s,ast.FunctionDef) and s.name in names) or
            (isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name) and s.targets[0].id in names)]
        if file.name=='build_k.py':
            family,=[s for s in tree.body if isinstance(s,ast.FunctionDef) and s.name=='family']
            safety,=[s for s in family.body if isinstance(s,ast.If) and 'grid exceeds K scalar pilot envelope' in ast.unparse(s)]
            # Adopt an explicit modern, still bounded cell count for this one target (3.71e9 vs legacy 2.5e9).
            node,=[s for s in ast.walk(safety.test) if isinstance(s,ast.Constant) and s.value==2.5e9]
            node.value=3.8e9
        exec(compile(tree,str(file),'exec'),space)
    provenance['geometry_j.py']=sha(J/'geometry_j.py')
    routes,source=geometry_j.read_sources()
    events=space['inventory']()
    old=[r for r in rows(K/'native_endpoints.csv') if r['family']=='pair743' and r['variant']=='pilot']
    assert len(old)==4
    pilot=space['family']('pair743','pilot',1,0,routes,events,source)
    for r in old:
        src=K/r['raw_dir']
        assert (src/'design.ind').read_bytes()==space['make_deck'](pilot,r['case'])
        assert sha(src/'design.ind')==jread(src/'case.json')['deck_sha256']
        assert sha(src/'out.mon')==jread(src/'result.json')['checksums']['out.mon']
    base=space['family']('pair743','base',1,0,routes,events,source)
    assert base['window_cells_per_slice']==183612 and abs(base['window_z_um'][-1]-7077.736)<.001
    assert base['event_ids']==[568,579] and len(base['main_pieces'])==1 and base['main_pieces'][0]['kind']=='line'
    m={k:space['make_deck'](base,k) for k in LABELS}
    return provenance,m,pilot,base,old
def plan():
    provenance,designs,pilot,base,old=source_geometry()
    raw=K/old[0]['raw_dir'];basis={p.name:p for p in raw.glob('basis?.dat')}
    assert {k:sha(p) for k,p in basis.items()}==jread(raw/'case.json')['basis_sha256']
    jobs=[]
    for adjusted in [False,True]:
        label='normal' if adjusted else 'original'
        selected=[]
        for i,k in enumerate(LABELS):
            if adjusted and i==0:selected.append('p8_k743_original0');continue
            data=designs[k]
            if adjusted:
                # ARC_FREE already keeps transverse width in the local normal. This control removes extra end corrections.
                assert data.count(b'arc_type = ARC_FREE')==2
                data,n=re.subn(rb'(?m)^(\t(?:begin|end)\.width = )[\d.]+$',rb'\g<1>7.000000000000',data)
                assert n==6
            met=dict(**base,case=k,branch_width=label,source_hashes=provenance,legacy_base_withheld=True)
            name='k743_'+label+str(i)
            job=native(name,data,basis,met,['-hide','design.ind','prefix=out','wait=0','num_threads=1','monitor_step_size=2'],
                       23.55+int(adjusted)*1.15+i*.01,ram=200,deps=['p8_check_m581_m'])
            jobs.append(job);selected.append(job['id'])
        jobs.append(after('k743_q_'+label,['p8_743.py','reduce',*selected],['comparison.json','trace.csv.gz'],19.09,selected,ram=140))
    save('phase5_K_743_geometry.json',dict(inputs=provenance,pilot=pilot,base=base,pilot_decks_byte_identical=True,
        old_native_dirs={r['case']:str(K/r['raw_dir']) for r in old},
        old_cell_steps_limit=2.5e9,single_case_limit=3.8e9,est_cell_steps=base['window_cells_per_slice']*math.ceil(base['window_z_um'][-1]/base['step_um'])))
    emit('06_k743',jobs)
def read_k(p):
    with p.open('r',encoding='ascii') as f:
        hd=[next(f).split(':',1)[1].split() for _ in range(5)]
        assert hd[1]==['1','1','1','0'] and hd[2]==['FILE_POWER']*3+['TOTAL_POWER']
        a=[]
        for l in f:
            if l.strip():
                z,x,y,w,t=map(float,l.split());a.append((z,x,t,y,w))
    assert len(a)>2600 and a[0][0]==0 and all(a[i+1][0]>a[i][0] for i in range(len(a)-1))
    return a
def reduce(names):
    meta=jread(ROOT/'phase5_K_743_geometry.json')
    out={}
    for label in ['2020.03_pilot','2026_base']:
        loc=[Path(meta['old_native_dirs'][k]) for k in LABELS] if label=='2020.03_pilot' else [JOBS/name[3:] for name in names]
        data=[read_k(p/'out.mon') for p in loc]
        res={k:contrast(x,data[0]) for k,x in zip(LABELS[1:],data[1:])}
        trace=[];zmax=data[0][-1][0]
        for group in zip(*data):
            rec=dict(z_um=group[0][0])
            for sc in ('fund','guided','window'):
                t,a,b,ab=[case_values(r)[sc] for r in group]
                rec[sc+'_interaction_db']=-db(ab*t,a*b)
            trace.append(rec)
        summary={}
        for sc in ('fund','guided','window'):
            key=sc+'_interaction_db';last=[r[key] for r in trace if r['z_um']>=zmax-10.]
            summary[key]=last[-1];summary[sc+'_span_db']=max(last)-min(last)
        out[label]=dict(monitor_sha256=[sha(p/'out.mon') for p in loc],arm_results=res,summary=summary)
        if label=='2026_base':table(Path.cwd()/'trace.csv.gz',trace)
    save(Path.cwd()/'comparison.json',dict(arms=names,results=out))
    print({k:v['summary'] for k,v in out.items()})
if __name__=='__main__':
    if len(sys.argv)==1:plan()
    else:assert sys.argv[1]=='reduce';reduce(sys.argv[2:])

