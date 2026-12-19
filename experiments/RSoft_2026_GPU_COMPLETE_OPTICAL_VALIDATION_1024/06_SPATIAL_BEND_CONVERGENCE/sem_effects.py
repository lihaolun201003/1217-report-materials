"""Matched-control comparisons for the same spatial histories at three transverse basis sizes.

Only a paraxial numerical parameter is crossed. Material, geometry, absorption
layer and launch stay fixed. A scalar one-way square root is another model.
"""
from aggregate import *
D=P/'kbar'
CASES=('LL','LH','HL','HH','mean','root')
NAMES=('209','421','118','O0_610','O1_610','O2_610')
def registered(items):
    data=[];quality=[];science=[]
    for dim in (24,28,32):
        key='bfit_kbar_sem_'+str(dim)
        if key not in items:continue
        d,m=items[key]
        for f in ('results.csv','sections.csv','diagnostics.json','controls.csv'):assert sha(d/f)==m['outputs'][f]
        z=load(d/'diagnostics.json');a=load(d/'input.json')
        assert z['lock']==sha(D/'predictions.json') and z['input_sha']==sha(d/'input.json')
        assert z['driver_sha']==sha(P/'kbar_sem.py')==a['script_hash']
        assert z['max_error_db']<=a['legacy_replay_tolerance_db'] and z['replayed']>=2
        c=read(d/'controls.csv');rows=read(d/'results.csv')
        assert len(rows)==36 and len(c)==3 and all(float(k['composition'])<1e-8 and float(k['d4_mirror'])<1e-8 for k in c)
        assert {(q['name'],q['case']) for q in rows}=={(n,k) for n in NAMES for k in CASES}
        for q in rows:
            assert val(q,'dim')==dim and q['seq_key']==a['source'][q['name']]['sequence_sha']
            assert val(q,'maximum_step_gain')<1.e-7 and val(q,'rounding_integral_rad')<1.e-8
            for scope in ('fund','guided'):
                assert abs(val(q,scope+'_db')+10*math.log10(val(q,scope)/val(q,'ref_'+scope)))<1.e-10
            data.append(dict(**q,id=key,generated=not bool(q['archive_hash']),raw_hash=m['outputs']['results.csv'],
                             evidence=(d/'results.csv').relative_to(R).as_posix()))
        guide=a['control'][f's{dim}w']['guide'];forward=a['control'][f'h{dim}w']['guide']
        beat=guide['beat_um'];hbeat=forward['beat_um'];match=a['nref']['matched']
        mismatch=beat*match/a['nref']['low']-hbeat
        assert abs(mismatch)<1.e-9
        quality.append(dict(dim=dim,**z,low_beat_um=beat,high_beat_um=beat*a['nref']['high']/a['nref']['low'],
             matched_beat_um=beat*match/a['nref']['low'],forward_beat_um=hbeat,beat_mismatch_um=mismatch,
             max_composition=max(val(q,'composition') for q in c),max_mirror=max(val(q,'d4_mirror') for q in c)))
        science.append(dict(id=key,status='PARTIALLY_VALIDATED',evidence=(d/'results.csv').relative_to(R).as_posix(),
             reason=f'谱元 {dim}×{dim} 横向基保留全部模态。成分换位、镜像、幂传播及历史基线复算通过。只用于标量敏感性。'))
    return data,quality,science
def factorial(q):
    effects=[]
    for n in ('209','421','118','O0_610','O1_610','O2_610','O2-O0','O1-O0','O2-O1'):
        for grid in sorted({v['dim'] for v in q},key=int):
            for scope in ('fund','guided','window'):
                current={(v['name'],v['case']):v for v in q if v['dim']==grid}
                def value(key):
                    if '-' in n:
                        a,b=n.split('-')
                        col=scope+'_total_db' if scope!='window' else scope+'_db'
                        return val(current[a+'_610',key],col)-val(current[b+'_610',key],col)
                    return val(current[n,key],scope+'_db')
                values={k:value(k) for k in CASES}
                low,bc,sc,high,matched,root=(values[k] for k in CASES)
                straight=.5*(sc-low+high-bc);bent=.5*(bc-low+high-sc)
                err=(straight+bent)-(high-low)
                assert abs(err)<1.e-10
                change=abs(high-low)
                effects.append(dict(name=n,dim=grid,scope=scope,quantity='total contrast' if '-' in n and scope!='window' else 'excess',
                    **{k+'_db':z for k,z in values.items()},
                    HH_minus_LL_db=high-low,straight_reference_effect_db=straight,bend_reference_effect_db=bent,
                    interaction_db=high-sc-bc+low,arithmetic_error_db=err,
                    signed_straight_share=straight/(high-low) if change>1.e-9 else None,
                    mean_minus_root_db=matched-root,mean_vs_root_within005=abs(matched-root)<=EPS,
                    reference_sensitive=change>EPS,
                    sign_reversal_above005=bool(low*high<0 and min(abs(low),abs(high))>EPS) if '-' in n else None))
    return effects
def evidence_grid(terms):
    rows=[]
    for key in sorted({(r['name'],r['scope']) for r in terms}):
        by={int(v['dim']):v for v in terms if (v['name'],v['scope'])==key}
        for field in [*(k+'_db' for k in CASES),'straight_reference_effect_db','bend_reference_effect_db','HH_minus_LL_db','mean_minus_root_db']:
            vals={f'basis{n}_db':by[n][field] for n in by}
            changes={f'change_{a}_{b}_db':by[b][field]-by[a][field] if a in by and b in by else None for a,b in ((24,28),(28,32))}
            full=len(by)==3;stable=max(map(abs,changes.values()))<=EPS if full else None
            rows.append(dict(name=key[0],scope=key[1],measure=field,**vals,**changes,n_basis=len(by),
                      all_adjacent_within005=stable,range_db=max(vals.values())-min(vals.values()),
                      decision='pending' if not full else ('within005' if stable else 'sensitive')))
    return rows
def comparisons(rows):
    result=[]
    def add(level,solver,dim,by,tag):
        for a,b in [('O2','O0'),('O2','O1'),('O1','O0')]:
            if a not in by or b not in by:continue
            for scope in ('fund','guided'):
                x,y=by[a],by[b];f=scope+'_total_db'
                if solver=='BeamPROP_2026' and scope=='fund':f='total_db'
                delta=val(x,f)-val(y,f)
                result.append(dict(contrast=a+'-'+b,solver=solver,level=level,basis=dim,scope=scope,method=tag,
                      treatment_db=val(x,f),reference_db=val(y,f),delta_db=delta,more_than_005=abs(delta)>EPS,
                      lower=a if delta<-EPS else b if delta>EPS else 'within_005',source_A=x['evidence'],source_B=y['evidence']))
    for g in ('M','F','U'):
        add(g,'BeamPROP_2026',None,{q['board']:q for q in readq(B/'direct_610.csv') if q['tier']==g},'dynamic')
    for n in ('24','28','32'):
        for key in CASES:
            group={q['name'][:2]:q for q in rows if q['dim']==n and q['name'].endswith('610') and q['case']==key}
            add(key,'independent_spectral_element',n,group,'one-way square root' if key=='root' else 'paraxial '+key)
    return result
def update(items):
    data,quality,science=registered(items)
    if not data:return
    effects=factorial(data);grids=evidence_grid(effects)
    for fname,rows in [('sem_readouts',data),('sem_quality',quality),('sem_factorial',effects),('sem_screen',grids)]:
        table(D/(fname+'.csv'),rows)
    table(B/'direct_610_model_sensitivity.csv',comparisons(data))
    table(P/'sem_controls.science.csv',science)
if __name__=='__main__':
    from reduce import done
    update(done())
