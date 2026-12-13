"""Targeted modal-vs-BeamPROP comparisons for the F3/F5 experiment.
Rank whole triples using s28w and h28w *before* inspecting any of these
native responses. Add the off-grid E/F example from the standalone CLI.
"""
from footprint import DIR,S,ROOT,CONTROL,LABEL,differences
from study_jobs import *
from postbeam import compare,valid_success,read_monitor
from screen_pair import setup,model,TIERS
import native_queue as nq
PROTOCOL=DIR/'native_protocol.json'
def picks():
    rows=cread(DIR/'contrast.csv')
    x={(r['pair'],r['level'],r['family'],r['minus']):float(r['including_prop_db']) for r in rows
       if r['scope']=='fund' and r['both_central']=='True'}
    ids={r[0] for r in x if r[2]=='F5'}
    assert len(ids)==70
    def pair(p,a='F3',b='E'):
        return [x[p,l,a,b] for l in ('s28w','h28w')]
    chosen={}
    for name,score in [('F3_favorable',lambda p:max(pair(p))),('E_favorable',lambda p:-min(pair(p))),
          ('vertical_returns',lambda p:-min(pair(p,'F5','F3'))),
          ('near_tie',lambda p:max(map(abs,pair(p))))]:
        p=min(ids-set(chosen),key=lambda p:(score(p),p))
        chosen[p]=dict(reason=name,F3_E=pair(p),F5_E=pair(p,'F5'))
    # Supplement the extrema with a single fixed-angle, fixed-rise series.
    # This was added after inspecting s28w. No BP labels were available.
    for p in ('foot12','foot13','foot14'):
        assert p in ids
        chosen.setdefault(p,dict(reason='five_deg_300_um',F3_E=pair(p),F5_E=pair(p,'F5')))
    return chosen

def work():
    c=picks()
    db=jread(DIR/'geometry.json')
    db={k:v for k,v in db.items() if v['meta']['pair'] in c}
    example=jread(model.OUT/'screen_example.json')
    for name,r in example['predictions'].items():
        n='offgrid_'+name
        s=r['sequence_um_inv_um'];v=example['query']
        db[n]=dict(meta=dict(id=n,pair='offgrid',family=name,length_mm=r['length_mm'],
            propagation_db=r['propagation_db'],local_shape=False,theta_deg=v['heading_change_deg'],height_um=v['rise_um'],
            radius_mm=v['radius_mm'],extra_mm=None,sequence_sha=uid(s)),sequence=s)
    assert len(db)==3*len(c)+2
    decks=[]
    for t in ('M','F'):
        for k,v in db.items():
            p=v['meta']['pair']
            if p in c and c[p]['reason']=='near_tie' and p not in ('foot12','foot13','foot14') and t=='F':continue
            decks.append(job(k,v['sequence'],'footprint'+t,options=CONFIGS[t],kind=LABEL))
    spec=dict(selection=c,comparison_sha=sha(DIR/'contrast.csv'),geometry_hash=uid(db),
        example_sha=sha(model.OUT/'screen_example.json'),jobs=uid(decks),predictions='straight_s24w',
        rule='F3 v E min of upper, max of lower; F5 v F3 max of lower; near-tie min of absolute upper envelope. Distinct groups. Add matched 5 degree, 300 um series after s28w. Plus CLI example.')
    if PROTOCOL.is_file():
        current=jread(PROTOCOL);assert spec==current['spec']
        assert sha(DIR/'locked.csv')==current['locked_sha']
    else:
        assert not (S/LABEL).exists()
        s,fn,cfg=setup()
        rows=[]
        for i,r in db.items():
            z=model.propagate(s,fn,r['sequence'])
            for t in TIERS:
                rows.append(dict(**r['meta'],tier=t,**z[t]))
                if i.startswith('offgrid'):
                    assert abs(z[t]['fund_db']-example['predictions'][i[-1]]['by_calibration'][t]['fund_db'])<1.e-8
        cwrite(DIR/'locked.csv',rows);jwrite(PROTOCOL,dict(utc=utc(),spec=spec,locked_sha=sha(DIR/'locked.csv')))
    print('jobs',len(decks),'M eq',round(sum(r['settings']['length_um']/r['settings']['dz'] for r in decks)*1.e-6,4),c,flush=True)
    return db,decks


def inspect(db,decks,strict):
    pred={(r['id'],r['tier']):r for r in cread(DIR/'locked.csv')}
    chosen=jread(PROTOCOL)
    items=[]
    for a in decks:
        i=a['name'];t=a['tier'][-1];row=db[i]['meta'];p=row['pair']
        ok=list((S/LABEL/i/a['tier']).glob('*/success.json'))
        if not ok:continue
        f,=ok;design,d,result=valid_success(f)
        rp,=[z for z in (S/'beam_mode'/'A'/t).glob('*/success.json') if jread(z.parent/'input.json')['settings']['length_um']>=75000]
        ref,rd,rr=valid_success(rp)
        assert result['start_utc']>chosen['utc'] and uid(design['sequence'])==row['sequence_sha']
        assert result['solver_sha256']==rr['solver_sha256'] and result['basis_sha256']==rr['basis_sha256']
        assert all(design['settings'][k]==ref['settings'][k] for k in ('dx','dz','pad'))
        assert design['settings']==a['settings']
        y=compare(d,rd,100,design['settings']['length_um'],design['settings']['dz'])
        assert y['input_fund']>.99999
        v=dict(**row,level='BP_'+t,selection='offgrid' if p=='offgrid' else chosen['spec']['selection'][p]['reason'],
            source=d.relative_to(S).as_posix(),input_sha=result['design_sha256'],output_sha=result['outputs']['out.mon'],
            reference_sha=rr['outputs']['out.mon'],field_sha=result['outputs']['out.fld'],utc=result['start_utc'],**y)
        src=DIR/'decks';src.mkdir(exist_ok=True)
        (src/(i+'_'+t+'.ind')).write_bytes((d/'design.ind').read_bytes())
        for scope in ('fund','guided'):
            k=scope+'_db';x=float(pred[i,t][k])
            v['straight_s24w_'+k]=x
            v['residual_'+k]=x-y[k]
        read_monitor.cache_clear();items.append(v)
    print(len(items),len(decks))
    if strict:
        assert len(items)==len(decks)
        cwrite(DIR/'native.csv',items)
        differences(items,DIR/'native_contrast.csv')
        for label in ('BP_M','BP_F'):
            for scope in ('fund','guided'):
                x=np.array([r['residual_'+scope+'_db'] for r in items if r['level']==label])
                print(label,scope,len(x),np.mean(abs(x)),max(abs(x)))
if __name__=='__main__':
    db,decks=work()
    if '--run' in sys.argv:
        nq.NROOT=S/LABEL;CONTROL.mkdir(exist_ok=True,parents=True)
        if not (CONTROL/'limit.txt').exists():(CONTROL/'limit.txt').write_text('1')
        with (CONTROL/'lock').open('a+b') as f:
            if not f.tell():f.write(b'X');f.flush()
            f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            nq.run(decks,LABEL,15)
    if '--check' in sys.argv or '--final' in sys.argv:inspect(db,decks,'--final' in sys.argv)

