"""Adaptive priority grid and absorbing-layer thickness controls.
The selection is explicitly conditional on observed pml and model results. It
is a discrepancy investigation, never part of a blind validation sample.
"""
from study_jobs import *
import native_queue as nq
from postbeam import NR,CV
import re

OUT=CV/'refinement'
PARTS=ROOT/'07_loss_model_fitting/propagator/full_route/variable_reference/parts.csv'
WIDTHS={'pml5':(24.,5.),'pml75':(24.,7.5),'pmlWide':(30.,7.5)}
RULE=.005
def score():
    _,ids=selection()
    p={v['id']:v for v in cread(PARTS) if v['id'] in ids}
    assert len(p)==49
    rows=[]
    for k in ids:
        values={g+'_'+a+'_db':float(p[k][g+'_'+a+'_db']) for g in 'MFU' for a in ('fund','guided')}
        span=max(float(np.ptp([values[g+'_'+a+'_db'] for g in 'MFU'])) for a in ('fund','guided'))
        rows.append(dict(id=k,range_db=span,add_X=span>RULE,**values))
    t={(v['id'],v['tier']):v for v in cread(NR/'beam_pairs.csv')}
    extra=[]
    for k in [*ids[:5],'V50','V450']:
        deltas={a+'_delta_db':float(t[k,'pml'][a+'_db'])-float(t[k,'M'][a+'_db']) for a in ('fund','guided')}
        extra.append(dict(id=k,add_widths=max(map(abs,deltas.values()))>RULE,**deltas))
    return rows,extra

def planned():
    grid,bc=score()
    db,ids=selection()
    selected={v['id']:db[v['id']]['sequence'] for v in sorted(grid,key=lambda z:-z['range_db']) if v['add_X']}
    sub={v['id']:vertical(int(v['id'][1:])) if v['id'].startswith('V') else db[v['id']]['sequence']
         for v in sorted(bc,key=lambda z:-max(abs(z['fund_delta_db']),abs(z['guided_delta_db']))) if v['add_widths']}
    assert len(selected)==10 and len(sub)==4 and set(selected).isdisjoint(ids[:5])
    out=matched_panel(selected,'X',kind='stress_grid',refname='A_priority')
    for tier,(pad,width) in WIDTHS.items():
        CONFIGS[tier]=dict(CONFIGS['M'],bc='BC_PML',pad=pad)
        work=matched_panel(sub,tier,kind='boundary')
        for a in work:
            design=a['design']
            assert design.count('bc_type = BC_PML')==1 and 'pml_width_' not in design
            a['design']=design.replace('bc_type = BC_PML',f'bc_type = BC_PML\npml_width_x = {width}\npml_width_y = {width}')
            a['settings']['pml_width_um']=width
        out.extend(work)
    assert len(out)==26
    return out

def registry(jobs):
    p=OUT/'protocol.json'
    grid,bc=score()
    spec=dict(rule_db=RULE,grid='49, max M/F/U span over both powers in the variable-reference modal model',
        boundary='7, max absolute difference of default BC_PML vs BC_STBC over both powers',
        selection='adaptive, not blind',source_sha256=sha(PARTS),grid_decision_sha256=uid(grid),boundary_decision_sha256=uid(bc),
        jobs=[dict(id=a['name'],tier=a['tier'],settings=a['settings'],design_sha256=sha(a['design'].encode())) for a in jobs])
    if p.is_file():assert jread(p)['spec']==spec,'changed refinement selection'
    else:
        cwrite(OUT/'grid_selection.csv',grid)
        cwrite(OUT/'boundary_selection.csv',bc)
        jwrite(p,dict(frozen_utc=utc(),spec=spec))
    print(len(jobs),'cases',len(set(r['id'] for r in spec['jobs'])),uid(spec))
def mesh(path,pad,width):
    log=(S/path/'log.txt').read_text(errors='replace')
    xy=[(int(a),int(b)) for a,b in re.findall(r'NX=(\d+),? NY=(\d+)',log)]
    n=round(2*pad/.25)+1;m=n+round(2*width/.25)
    assert xy==[(n,n),(m,m)],(path,xy,n,m)
    return n,m
def report():
    t={(v['id'],v['tier']):v for v in cread(NR/'beam_pairs.csv')}
    out=[]
    for v in score()[1]:
        k=v['id']
        for tier,(pad,width) in {'pml':(24.,2.5),**(WIDTHS if v['add_widths'] else {})}.items():
            r=t[k,tier]
            n,m=mesh(r['path'],pad,width)
            assert (n,m)==mesh(r['ref_path'],pad,width)
            for a in ('fund','guided','window'):
                def val(z):return float(t[k,z][a+'_db'])
                ref='wide' if tier=='pmlWide' else 'M'
                out.append(dict(id=k,tier=tier,scope=a,pad_um=pad,pml_each_side_um=width,
                    interior_size=n,padded_size=m,reference=ref,pml_db=val(tier),stbc_db=val(ref),
                    delta_same_pad_db=val(tier)-val(ref),delta_M_db=val(tier)-val('M'),delta_default_pml_db=val(tier)-val('pml'),
                    monitor_sha256=r['monitor_sha256']))
    assert len(out)==57
    cwrite(OUT/'boundary_thickness.csv',out)
    for tier in ['pml',*WIDTHS]:
        print(tier,[(r['id'][:5],round(r['delta_same_pad_db'],6)) for r in out if r['tier']==tier and r['scope']=='fund'])
if __name__=='__main__':
    jobs=planned()
    registry(jobs)
    if '--run' in sys.argv:
        q=S/'queues/refine_numerics';q.mkdir(parents=True,exist_ok=True)
        if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
        nq.run(jobs,'refine_numerics',15)
        assert all(nq.complete(a) for a in jobs)
    if '--report' in sys.argv:report()

