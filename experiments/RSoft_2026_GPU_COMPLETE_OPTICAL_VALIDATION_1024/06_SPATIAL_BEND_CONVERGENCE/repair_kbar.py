"""Receipt-gated replacement of symbolic kbar requests. Originals are kept intact."""
from prepare_kbar import *
from verify_migration import readmon

K0=2*math.pi/1.31
def receipt(path,target=None):
    txt=path.read_text(encoding='ascii');d={}
    for line in txt.split('\n\nsegment')[0].splitlines():
        if ' = ' in line:
            key,value=line.strip().split(' = ',1)
            if key in ['kbar','kbar_value','kbar_dynamic','free_space_wavelength','delta','background_index']:
                assert key not in d;d[key]=value
    assert d['kbar_dynamic']=='0' and float(d['free_space_wavelength'])==1.31
    assert float(d['background_index'])==1.5 and float(d['delta'])==.0065
    kbar=float(d['kbar_value']);idx=kbar/K0
    if target is not None:
        assert abs(idx-target)<2.e-10 and abs(float(d['kbar'])-kbar)<1.e-10
    return dict(receipt_sha=sha(path),reference_k_requested=d.get('kbar','default'),
                reference_k_read=kbar,reference_index_read=idx)

def inspect():
    checks={}
    launch=jread(D/'probe/designs.json')
    for name,requested in launch['plans']:
        d=P/'jobs'/('fixed_mix_probe_'+name+'_M')
        task=jread(d/'task.json');assert task['state']=='COMPLETED'
        assert task['inputs']['incident.dat']==launch['launch_sha']==sha(d/'incident.dat')
        assert task['inputs']['design.ind']==sha(d/'design.ind')
        for k in ('out.mon','out.fld','out.run'):assert sha(d/k)==task['outputs'][k]
        rec=receipt(d/'out.run',{'literalL':N['low'],'literalH':N['high']}.get(name))
        m=readmon(d/'out.mon');z=m[:,0]
        assert len(z)==481 and np.all(np.diff(z)==1)
        def delta(x):
            return np.polyfit(z-z.mean(),np.unwrap(np.radians(x)),1)[0]
        q=delta(m[:,5])/K0;beat=-2.*math.pi/delta(m[:,7]-m[:,5])
        checks[name]=dict(id=task['id'],test=name,input='; '.join(requested),**rec,
           carrier_residual_index=q,beat_um=beat,monitor_sha=sha(d/'out.mon'),field_sha=sha(d/'out.fld'),
           evidence=(d/'out.run').relative_to(R).as_posix())
    assert len(set(checks[k]['monitor_sha'] for k in ('symbolL','symbolH','default')))==1
    assert checks['external']['field_sha']==checks['literalL']['field_sha']
    lo,hi=[checks['literal'+t] for t in 'LH']
    assert abs(lo['carrier_residual_index']-hi['carrier_residual_index']-(N['high']-N['low']))<1.e-5
    assert abs((hi['beat_um']-lo['beat_um'])/(lo['beat_um']*(N['high']/N['low']-1))-1)<.02
    assert lo['field_sha']!=hi['field_sha']
    cwrite(D/'probe/observations.csv',list(checks.values()))
    return checks

def prepare():
    checks=inspect()
    plan=jread(D/'predictions.json');base=P/'71_kbar05.queue.jsonl'
    prior=[json.loads(l) for l in base.read_text(encoding='utf8').splitlines()]
    hold=R/'17_AUTOMATION/hold_kbar_check.json'
    held={k for k,p,state in jread(hold)['observed'] if state=='NOT_STARTED'}
    assert len(held)==6 and len(prior)==10
    index=[];specs=[];negative=[]
    for original in prior:
        old=R/original['cwd'];a=jread(old/'case.json');g=a['details']
        rid=g['source_rid'];variant=g['variant'];nref=N[variant]
        mixed=rid in ('118','610')
        src=SOURCES[rid];source=jread(src/'case.json')
        assert a['id']==original['id'] and g['lock_sha']==sha(D/'predictions.json')
        assert a['design_sha256']==sha(old/'design.ind')
        assert g['source_sha']==sha(src/'design.ind')==plan['sources'][rid]['design_sha']
        assert (a['id'] in held)==(not mixed)
        if mixed:
            t=jread(old/'task.json')
            assert t['state']=='COMPLETED' and t['inputs']['incident.dat']==sha(src/'incident.dat')
            for name in ['out.mon','out.fld']:assert t['outputs'][name]==sha(old/name)
            negative.append(dict(id=a['id'],source_rid=rid,request=variant,requested_index=nref,
                actual_index='not recorded',proof='identical complex field and monitor for both symbolic requests',
                monitor_sha=sha(old/'out.mon'),field_sha=sha(old/'out.fld'),evidence=(old/'task.json').relative_to(R).as_posix()))
        else:assert not (old/'task.json').exists()
        text=(src/'design.ind').read_text(encoding='ascii')
        anchor='pade_order_denominator = 0\n'
        assert text.count(anchor)==1 and 'kbar' not in text and 'run_output' not in text
        added=f'run_output = 1\nkbar_dynamic = 0\nkbar = {K0*nref:.15g}\n'
        new=text.replace(anchor,anchor+added)
        raw=dict(design=new,settings=a['settings'],args=a['cmd'][6:],expected=[*a['expected'],'out.run'])
        note=dict(g,replaces=original['id'],previous_design_sha=a['design_sha256'],
                  carrier_k=K0*nref,receipt_required=True,pilot_sha=sha(D/'probe/observations.csv'))
        ref=None if a['ref'] else a['reference'].replace('fixed05_r','fixed05_decimal_r')
        spec=normal_case(P,a['group'],'decimal_'+a['name'],a['tier'],a['sequence'],original['priority'],
                  refid=ref,as_ref=a['ref'],details=note,raw=raw,
                  addfiles={'incident.dat':src/'incident.dat'} if mixed else None)
        spec.update(group='kbar05',limit=2)
        if ref:spec['deps']=[ref]
        d=R/spec['cwd'];b=jread(d/'case.json')
        assert (d/'design.ind').read_text(encoding='ascii').replace(added,'')==text
        for name in ['sequence','basis_sha256','cmd','settings']:assert b[name]==a[name]
        index.append(dict(original_id=a['id'],original_status='NEGATIVE_CONTROL' if mixed else 'BLOCKED_SUPERSEDED',
            replacement_id=b['id'],source_rid=rid,variant=variant,requested_index=nref,requested_k=K0*nref,
            preserved_geometry_sha=a['sequence_sha256'],original_sha=a['design_sha256'],replacement_sha=b['design_sha256'],
            input_sha=sha(base),hold_sha=sha(hold),pilot_sha=note['pilot_sha'],plan_sha=g['lock_sha'],
            replacement_path=spec['cwd'],priority=spec['priority']))
        specs.append(spec)
    for rid in ('118','610'):
        a,b=[x for x in negative if x['source_rid']==rid]
        for k in ('monitor_sha','field_sha'):assert a[k]==b[k]
    assert all(set(x['deps']).issubset({y['id'] for y in specs}) for x in specs)
    cwrite(D/'negative_controls.csv',negative)
    cwrite(D/'replacements.csv',index)
    archive_panel(P,'75_kbar_decimal',specs)
    f=P/'75_kbar_decimal.pending.jsonl'
    if f.exists() and '--activate' in sys.argv:f.replace(P/'75_kbar_decimal.queue.jsonl')

if __name__=='__main__':prepare()
