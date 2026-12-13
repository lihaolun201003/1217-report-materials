"""Build the frozen finite-support v3 release from the accepted measurements only."""
import gzip
from recipes import *
from postbeam import NR,CV,ME
from numerics import table,EPS
from collections import Counter
from field import vertical

def blocks(tag):
    with gzip.open(ME/'coherent'/(tag+'_blocks.csv.gz'),'rt',encoding='utf-8-sig') as f:
        a={r['id']:r for r in csv.DictReader(f)}
    assert len(a)==13597
    return a

def enrich(rows):
    """Pressure includes both existing independent solvers and measured MF scatter for the less sampled sites."""
    d={t:blocks(t) for t in ('h28w','s28w')}
    assert d['h28w'].keys()==d['s28w'].keys()=={r['id'] for r in rows}
    for s in api.SCOPES:
        y=s+'_db'
        scatter=max(float(a['MF_abs_db']) for a in cread(ROOT/'numerical_convergence.csv')
              if a['kind'] in ('through_ramp','long_ramp','skew_turn') and a['scope']==s and a['MF_abs_db'])
        for r in rows:
            extra=[]
            for t,vals in d.items():
                v=float(vals[r['id']][y])
                assert math.isfinite(v)
                r[s+'_'+t+'_db']=v
                extra.append(v)
            if r['tier']=='M':
                extra.extend((r[y]-scatter,r[y]+scatter))
                r[s+'_MF_stress_floor_db']=scatter
            r[s+'_lo_db']=max(0.,min([r[s+'_lo_db'],*extra]))
            r[s+'_hi_db']=max([r[s+'_hi_db'],*extra])
            if r['tier']=='scalar_M_guarded':
                r[y]=r[s+'_hi_db']
            assert r[s+'_lo_db']<=r[y]<=r[s+'_hi_db'] and r[y]>0

def add(row,s,c,lo,hi,state):
    c,lo,hi=map(float,[c,lo,hi])
    assert np.isfinite([c,lo,hi]).all() and lo<=c<=hi
    # An observed signed value may be unresolved. Retain it and charge
    # the measured upper pressure when a nominal positive cost is unavailable.
    assert hi>0
    if c<=0:
        row[s+'_signed_unresolved_db']=c
        c=hi;state='unresolved_upper_charge'
    row.update({s+'_db':c,s+'_lo_db':max(0.,lo),s+'_hi_db':hi,s+'_status':state})

def spatial_and_vertical():
    pts=jread(G/'centerlines.json')
    ids=jread(G/'spatial_hashes.json')
    nct={(r['id'],r['scope']):r for r in cread(ROOT/'numerical_convergence.csv')}
    beam=table(NR/'beam_pairs.csv')
    assert len(nct)==2*(184+15)
    sel=CV/'catalogue/selection.csv'
    assert sha(sel)==jread(sel.with_name('protocol.json'))['selection_sha256']
    required={r['id']:r['expanded_plan'] for r in cread(sel)}
    assert required.keys()==pts.keys()
    for (i,scope),u in nct.items():
        assert u['bpm_M_db'] and u['scalar_F_db'],(i,scope)
        if u['priority']=='True' or i not in pts:
            assert all(u['bpm_'+g+'_db'] for g in 'CMFU'),(i,scope)
        assert u['adopted_tier']==[t for t in 'CMFUXZ' if u['bpm_'+t+'_db']][-1]
    assert set(ids)=={k for k,v in pts.items() if v['kind']!='traditional'}
    out=[]
    for k,dig in ids.items():
        d=pts[k]
        t=nct[k,'fund']['adopted_tier']
        assert k==dig[:20] and t in ('M','F','U','X','Z')
        b=beam[k,t]
        assert float(b['input_fund'])>.9999 and abs(float(b['length_um'])-d['stats']['length_mm']*1000)<1e-6
        row=dict(id=k,kind=d['kind'],geometry_sha256=dig,sequence_sha256=uid(d['sequence']),
               length_mm=d['stats']['length_mm'],height_um=d['stats']['dz_um'],
               method='BeamPROP 3D scalar, transported frame, calibrated file launch, '+t,
               support='exact part digest, complete isolated part including internal transitions and turns',
               source='numerical_convergence.csv',tier=t,monitor_sha256=b['monitor_sha256'])
        for s in api.SCOPES:
            r=nct[k,s]
            assert t==r['adopted_tier'] and abs(float(r['value_db'])-float(b[s+'_db']))<1e-10
            assert r['bpm_M_db'] and r['scalar_F_db']
            add(row,s,r['value_db'],r['lower_db'],r['upper_db'],r['status'])
            row[s+'_fft_check_db']=float(r['scalar_F_db'])
            row[s+'_same_M_db']=float(r['bpm_M_db'])
            row[s+'_same_F_db']=float(r['bpm_F_db']) if r['bpm_F_db'] else None
            row[s+'_same_U_db']=float(r['bpm_U_db']) if r['bpm_U_db'] else None
        out.append(row)
    vert={'V'+v['height_um']:v for v in cread(RF/'optical_database/s_bend_loss_final.csv')}
    lab={r['id']:r for r in cread(NR/'vertical_laboratory.csv')}
    assert len(lab)==10 and lab.keys()==vert.keys()
    more=defaultdict(list)
    if (CV/'vertical_controls.csv').exists():
        for r in cread(CV/'vertical_controls.csv'):more[r['id']].append(r)
    reflection={(v['id'],v['scope']):v for v in cread(CV/'symmetry/vertical_direction.csv')}
    assert len(reflection)==12 and {k for k,s in reflection}=={'V50','V100','V200','V450'}
    diagnostic=[]
    for k,hist in vert.items():
        r=lab[k];h=int(r['height_um'])
        assert min(float(r[tag]) for tag in ['launch','ref_launch'])>.9999
        row=dict(id=k,kind='transition',height_um=h,length_mm=float(hist['arc_length_um'])/1000.,sequence_sha256=uid(vertical(h)),
             method='BeamPROP 3D Cartesian TAPER_ARC, calibrated file launch',
             support='R15 complete vertical biarc at discrete absolute height, aligned isotropic scalar square',
             source='03_real_geometry_simulations/vertical_laboratory.csv',tier='lab',monitor_sha256=r['mon_sha256'])
        assert abs(row['length_mm']*1000-sum(z[0] for z in vertical(h)))<1e-5
        for s in api.SCOPES:
            a=nct[k,s]
            y=float(r[s+'_db']);v1=float(hist['l'+s+'_db']);risk=float(hist['observed_'+s+'_uncertainty_db'])
            ad=float(a['value_db'])
            shift=max(abs(float(r[s+z])) for z in ['_projection_delta_db','_tail_span_db'])
            flip=reflection.get((k,s));opposite=None
            contrast=[float(w[s+'_db']) for w in more[k]]
            if flip:
                assert abs(float(flip['positive_db'])-y)<1.e-9
                assert float(flip['bend_reflected_field_overlap'])>.995
                assert abs(float(flip['end_delta_db']))<.0005
                opposite=float(flip['negative_db'])
                if not any(abs(opposite-w)<1.e-8 for w in contrast):contrast.append(opposite)
            row['vertical_parity']='reflected control and scalar symmetry' if flip else 'scalar symmetry, subset tested'
            row[s+'_reverse_height_db']=opposite
            d=max([shift,risk,abs(ad-y),.0005,*[abs(q-y) for q in contrast]])
            lo=min(y-d,v1-risk,float(a['lower_db']),*contrast);hi=max(y+d,v1+risk,float(a['upper_db']),*contrast)
            state='candidate' if d<=EPS and a['status']!='unconverged' else 'unconverged'
            add(row,s,y,lo,hi,state)
            row[s+'_v1_db']=v1; row[s+'_fft_check_db']=float(a['scalar_F_db'])
            row[s+'_same_M_db']=float(a['bpm_M_db']);row[s+'_same_F_db']=float(a['bpm_F_db'])
            row[s+'_same_U_db']=float(a['bpm_U_db'])
            diagnostic.append(dict(id=k,scope=s,lab_db=y,previous_v1_db=v1,prior_stress_db=risk,launch_change_db=y-v1,
                      negative_height_db=opposite,reverse_minus_forward_db=opposite-y if flip else None,
                      frame_db=ad,lab_minus_frame_db=y-ad,frame_status=a['status'],fft_F_db=a['scalar_F_db'],
                      fft_minus_lab_db=float(a['scalar_F_db'])-y,matched_tier=a['adopted_tier'],n_lab_controls=len(contrast),
                      additional_lab_db=contrast,monitor_or_projection_db=shift,lower_db=row[s+'_lo_db'],upper_db=hi,status=state))
        out.append(row)
    cwrite(CV/'vertical_reconciliation.csv',diagnostic)
    return out

def planar():
    checks=cread(CV/'symmetry/planar_direction.csv')
    assert len(checks)==48 and max(abs(float(x['delta_db'])) for x in checks)<1.e-8
    controls=cread(CV/'symmetry/square_checks.csv')
    assert len(controls)==54 and sum(x['test']=='vector_square' for x in controls)==12
    out=[]; inp=cread(G/'planar_domains.csv')
    checks={(r['group_id'],r['scope']):r for r in cread(CV/'planar_checks.csv')}
    for r in inp:
        i=r['group_id']
        seq=json.loads(r['sequence'])
        assert api.planar_key(seq)==tuple(map(tuple,seq))
        row=dict(id=i,kind='planar_block',sequence_mm=r['sequence'],length_mm=r['total_length_mm'],sequence_sha256=uid(seq),
             method='independent scalar split-step F, matched output lead, BPM controls',
             support='exact canonical planar arc group, normal rounded to 1e-12 /mm, length to 1e-9 mm',
             source='05_numerical_convergence/planar_checks.csv',tier='scalar_F')
        for s in api.SCOPES:
            a=checks[i,s]; assert a['anchor']=='False'
            if not a['scalar_F_db']:
                assert a['family']=='var_R' and a['scalar_M_db'] and float(a['hi_db'])>0
                row.update(tier='scalar_M_guarded',method='scalar M, upper pressure charged, no F and no standalone BeamPROP')
            add(row,s,a['scalar_F_db'] or a['scalar_M_db'],a['lo_db'],a['hi_db'],a['status'])
            row[s+'_same_M_db']=float(a['scalar_M_db'])
            row[s+'_same_F_db']=float(a['scalar_F_db']) if a['scalar_F_db'] else None
            if a.get('BPM_U_exit_db'):row[s+'_BPM_exit_db']=float(a['BPM_U_exit_db'])
            if a.get('BPM_M_isolated_db'):row[s+'_BPM_standalone_db']=float(a['BPM_M_isolated_db'])
        out.append(row)
    return out

def validate():
    api._catalog.cache_clear();api._frozen.cache_clear()
    lib,arcs=api._catalog()
    assert len(lib)==13597 and len(arcs)==13414
    assert len(api._frozen())==5120
    for k,row in lib.items():
        for s in api.SCOPES:
            v=api.lookup(k,s)
            if row['kind']=='planar_block':check=api.planar_loss(json.loads(row['sequence_mm']),s)
            elif row['kind']=='transition':check=api.vertical_loss(float(row['height_um']),scope=s)
            else:check=api.spatial_loss(k,s)
            assert v==check and v['value_db']>0 and v['lower_db']<=v['value_db']<=v['upper_db']
    for tag,rid in api._frozen():
        for s in api.SCOPES:
            val=api.frozen_crossing_loss(tag,rid,s)
            assert val['value_db']>=0
    tests=[api.lookup('missing'),api.vertical_loss(600),api.vertical_loss(150,20),api.spatial_loss('V50'),
           api.planar_loss([[1.,0]]),api.spatial_loss(dict(kind='through_ramp',pieces=[])),
           api.lookup('V50',wavelength_nm=1550.),api.frozen_crossing_loss('other',1),api.lookup('V100','all_vector')]
    assert all(v['status']=='out_of_domain' and v['value_db'] is None for v in tests)
    assert api.crosstalk()['absolute_power'] is None
    tested=set()
    for r in routes(BOARDS['Z1778'])+routes(BOARDS['Z2177']):
        for p in r['parts']:
            if p['kind'] in ('through_ramp','skew_turn','long_ramp'):
                h=key(p)
                assert api.spatial_loss(p)==api.lookup(h)
                assert api.spatial_loss(dict(p,new_parameter=0.1))['value_db'] is None
                tested.add(h)
    assert len(tested)==38
    print('DB integrity',len(lib),len(arcs),len(api._frozen()),len(tested),len(tests))
    return lib
def build():
    rows=spatial_and_vertical()+planar()
    assert len(rows)==13597
    enrich(rows)
    assert sum(r['tier']=='scalar_M_guarded' for r in rows)==257
    assert len(cread(DB/'frozen_crossings.csv'))==5120
    cwrite(DB/'library.csv',rows)
    lib=validate()
    info=[]
    for k in sorted({v['kind'] for v in rows}):
        for s in api.SCOPES:
            group=[r for r in rows if r['kind']==k]
            q=[r[s+'_db'] for r in group]
            info.append(dict(kind=k,scope=s,n=len(q),status=dict(Counter(r[s+'_status'] for r in group)),
                        min_db=min(q),median_db=np.median(q),max_db=max(q)))
    cwrite(DB.parent/'domain.csv',info)
    sources=[ROOT/'numerical_convergence.csv',NR/'beam_pairs.csv',NR/'vertical_laboratory.csv',CV/'vertical_reconciliation.csv',
         CV/'planar_checks.csv',CV/'symmetry/vertical_direction.csv',CV/'symmetry/planar_direction.csv',
         CV/'symmetry/square_checks.csv',G/'spatial_hashes.json',G/'planar_domains.csv',G/'route_recipes.csv.gz',
         NR/'planar_crossing/file_mode/node_validation.csv',NR/'planar_blocks.csv',ME/'coherent/h28w_blocks.csv.gz',
         ME/'coherent/s28w_blocks.csv.gz',ROOT/'evidence/scope_freeze.json',G/'input_boards.csv']
    hashsets={k:sha(DB/k) for k in ['library.csv','frozen_crossings.csv','optical_model.py']}
    jwrite(DB/'release.json',dict(name=api.VERSION,parameters=api.PARAMETERS,sha256=hashsets,release_id=uid(hashsets),
          baseline_sha256=sha(BOARDS['Z1778']),tiers=dict(Counter(r['tier'] for r in rows)),
          records=len(rows),directed_route_aggregates=5120,alpha_db_cm=.05,
          support='finite, no extrapolation, exact registered geometries only. Isolated additive budgets.',
          sources={p.relative_to(ROOT).as_posix():sha(p) for p in sources}))
    print('DB release',uid(hashsets),Counter(r['kind'] for r in rows))
if __name__=='__main__':
    if '--verify' in sys.argv:validate()
    else:build()

