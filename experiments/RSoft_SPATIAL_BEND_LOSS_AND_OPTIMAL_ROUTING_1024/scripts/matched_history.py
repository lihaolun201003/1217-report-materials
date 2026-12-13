"""Complete paired continuous histories, without changing any existing panels.

New full BeamPROP runs for the other nine Z2177/Z2188 route pairs at M,
F for the disputed #697, #873 and the single-bend exception #139.
Reuse #637/#897, the 211 mm M/F straight rulers and all local results.
An isolated alternative E at #139 is geometry-infeasible on the board.
The predicted source and control histories are sealed before solving.
"""
from study_jobs import *
import native_queue as nq
from postbeam import valid_success,read_monitor,compare,NR,ME
from history_report import route_bundle
from sem_routes import load
import gzip
from collections import defaultdict
BASE=ME/'whole'/'matched'
A=ROOT/'07_loss_model_fitting/propagator/full_route/variable_reference'
ALT=ROOT/'04_parameter_sweep/installed_sites'
Q='matched_history'
LOCK=BASE/'protocol.json'
PAIRS=cread(G/'matched_endpoints.csv')
TAGS=('Z2188','Z2177')
EXT={637,897};FINE=EXT|{697,873,139}
EID='alt_Z2177_139E'
def geos():
    out={}
    for tag in TAGS:
        board=routes(BOARDS[tag])
        for r in PAIRS:
            i=int(r['route_id'])
            a=board[i-1];assert a['route_id']==i
            out[tag,i]=a
    trial=jread(ALT/'site_geometry.json')[EID]
    md=trial['metadata'];assert md['route_id']==139 and md['board']=='Z2177' and not md['clearance_pass'] and md['nearest_route']==99
    seq=out['Z2177',139]['parts'];k=md['part']
    out['E139',139]=dict(parts=seq[:k]+trial['body']+seq[k+1:])
    return out,trial
def design():
    p=A/'coherent_paths.csv.gz'
    assert sha(p)==jread(A/'model.json')['sha256']
    with gzip.open(p,'rt') as f:v={r['seq_key']:r for r in csv.DictReader(f)}
    g,trial=geos()
    assertions=[];prediction=[];w=[]
    prev=[r for r in jread(S/'queues'/'extension'/'plan.json') if r['tier'] in ('route','routeF') and not r['ref']]
    rulers=jread(S/'queues'/'history_checks'/'plan.json')
    for (tag,i),a in g.items():
        z=derive(a['parts']);seq=z['sequence'];h=uid(seq)
        name=f'L{tag}_{i}'
        for t in ('M','F') if i in FINE else ('M',):
            prior=i in EXT
            tier=('route'+('F' if t=='F' else '')) if prior else 'match'+t
            if prior:
                device,=[e for e in prev if e['tier']==tier and e['name']==name]
                assert uid(device['sequence'])==h
            else:
                device=job(name,seq,tier,options=CONFIGS[t],kind='paired_history')
                w.append(device)
            L=device['settings']['length_um'];ruler,=[r for r in rulers if r['ref'] and r['tier']=='history'+t]
            assert L<ruler['settings']['length_um'] and abs(L-z['stats']['length_mm']*1000-200)<1.e-5
            assertions.append(dict(tag=tag,route_id=i,tier=tier,grid=t,seq_key=h,device=name,existing=prior,length_um=L-200,
                design_sha256=sha(device['design'].encode('ascii'))))
            if tag in TAGS:
                prediction.append(dict(board=tag,route_id=i,grid=t,seq_key=h,length_mm=(L-200)/1000,
                    **{c+'_db':float(v[h][t+'_'+c+'_db']) for c in ['fund','guided']}))
    j=job(EID,trial['sequence'],'matchF',options=CONFIGS['F'],kind='paired_site')
    w.append(j)
    w.sort(key=lambda q:(-q['settings']['length_um']/q['settings']['dz'],q['name']))
    assert len(w)==27 and len(assertions)==34 and len(prediction)==32 and len({(r['name'],r['tier']) for r in w})==27
    expected=uid([r['design'] for r in w])
    for tag in ['beam_mode','extension','joint_controls','history_checks','refine_numerics','whole_extremes']:
        a=jread(S/'queues'/tag/'plan.json')
        assert not {u['design'] for u in a}.intersection(u['design'] for u in w)
    protocol=dict(why='Exhaust remaining nine long M pairs. Extra F at 697 (local sign), 873 (small adverse change) and 139 (F versus E).',
           caveat='Exploratory mechanistic comparison. Previously available local and partial-route data. E139 is invalid for routing.',
           model_sha=sha(p),pairing=sha(G/'matched_endpoints.csv'),site_input=sha(ALT/'site_geometry.json'),
           prediction_hash=uid(prediction),witnesses=assertions,new_designs=expected,new_jobs=uid(w),
           added_local=dict(name=EID,grid='F',design_sha256=sha(j['design'].encode('ascii'))))
    if not LOCK.exists():
        assert not any((S/Q).glob('*/*/*/attempt-*/execution.json'))
        jwrite(LOCK,dict(utc=utc(),spec=protocol))
    assert jread(LOCK)['spec']==protocol
    cwrite(BASE/'predictions.csv',prediction)
    cost=sum(j['settings']['length_um']/j['settings']['dz'] for j in w)
    print(utc(),len(w),'new',len(assertions)-len(w)+1,'reuse',round(cost/1e6,3),'M eq',max(len(a['sequence']) for a in w),'max sections')
    return w,assertions,g
def locate(name,tier):
    base=S/(Q if tier.startswith('match') else 'beam_mode')
    pp=list((base/name/tier).glob('*/success.json'))
    if not pp:return
    p,=pp
    a,d,r=valid_success(p)
    assert a['tier']==tier and a['name']==name
    if tier.startswith('match'):assert r['start_utc']>jread(LOCK)['utc']
    return a,d,r
def read(name,tier,grid):
    dev=locate(name,tier)
    ref=locate('A','history'+grid)
    if not dev or not ref:return
    a,d,r=dev;ra,rd,rr=ref
    assert r['basis_sha256']==rr['basis_sha256'] and r['solver_sha256']==rr['solver_sha256']
    L=a['settings']['length_um'];dz=a['settings']['dz']
    assert L<=ra['settings']['length_um'] and ra['ref'] and not a['ref']
    assert all({k:v for k,v in x['settings'].items() if k!='length_um'}==CONFIGS[grid] for x in [a,ra])
    info=compare(d,rd,100,L,dz)
    info.update(tier=tier,grid=grid,lead_um=100,dz_um=dz,id=name,length_mm=(L-200)/1000,path=d.relative_to(S).as_posix(),
       ref_path=rd.relative_to(S).as_posix(),design_sha256=r['design_sha256'],monitor_sha256=r['outputs']['out.mon'],
       ref_sha256=rr['outputs']['out.mon'],field_sha256=r['outputs']['out.fld'],started_utc=r['start_utc'],ended_utc=r['end_utc'])
    return a,info
def collect(items,g,final):
    out=[];cuts=[]
    for q in items:
        v=read(q['device'],q['tier'],q['grid'])
        if not v:continue
        a,b=v;tag=q['tag'];i=q['route_id']
        assert q['design_sha256']==b['design_sha256'] and uid(a['sequence'])==q['seq_key']
        if final and not q['existing']:
            _,w=route_bundle(a,b,tag,i,g[tag,i])
            cuts.extend(w)
        out.append(dict(board=tag,route_id=i,sequence_sha=q['seq_key'],was_planned=q['existing'],**b))
        read_monitor.cache_clear()
    extra=read(EID,'matchF','F')
    print('monitors',len(out),'local trial',bool(extra))
    if final:
        assert len(out)==34 and extra
        cwrite(BASE/'paired_runs.csv',out)
        cwrite(BASE/'interfaces.csv',cuts)
        cwrite(BASE/'additional_local.csv',[extra[1]])

def score(official=False):
    rows=cread(BASE/'paired_runs.csv')
    new=cread(BASE/'additional_local.csv')[0]
    by={(v['board'],int(v['route_id']),v['grid']):v for v in rows}
    native={(v['id'],v['tier']):v for v in cread(NR/'beam_pairs.csv')}
    native[EID,'F']=new
    pred={(r['board'],int(r['route_id']),r['grid']):r for r in cread(BASE/'predictions.csv')}
    sem={(int(r['route_id']),r['level'],r['scope']):r for r in cread(ME/'coherent'/'replacement_check.csv')}
    if official:
        from board import require_accepted
        require_accepted()
        budget={(r['board'],int(r['route_id']),r['scope']):r for r in cread(ROOT/'per_route_loss.csv') if r['board'] in TAGS}
    res=[];sums=[]
    for r in PAIRS:
        i=int(r['route_id'])
        for t in ('M','F') if i in FINE else ('M',):
            p,q=[by[v,i,t] for v in TAGS]
            for scope in ['fund','guided']:
                k=scope+'_db'
                delta=lambda a,b:float(b[k])-float(a[k])
                src=native[r['control_id'],t];dst=native[r['new_id'],t]
                loc=delta(src,dst)
                d=delta(p,q)
                dp=.005*(float(q['length_mm'])-float(p['length_mm']))
                assert abs(dp-.005*(float(r['new_length_mm'])-float(r['control_length_mm'])))<1.e-8
                x,y=[pred[v,i,t] for v in TAGS]
                u=dict(route_id=i,scope=scope,grid=t,existing_fixed_panel=i in EXT,
                   D_control=r['control_id'],spatial=r['new_id'],D_local_db=float(src[k]),EF_local_db=float(dst[k]),
                   local_delta_db=loc,whole_2188_db=float(p[k]),whole_2177_db=float(q[k]),whole_delta_db=d,
                   history_effect_db=d-loc,local_better=loc<0,whole_better=d<0,sign_changed=d*loc<0,
                   propagation_delta_db=dp,whole_total_delta_db=d+dp,local_total_delta_db=loc+dp,
                   variable_k_delta_db=delta(x,y),variable_k_error_db=delta(x,y)-d,
                   variable_k_2188_error_db=delta(p,x),variable_k_2177_error_db=delta(q,y))
                for model in ['s28w','h28w','s32w','h32w']:
                    w=float(sem[i,model,scope]['continuous_route_delta_db'])
                    u[model+'_db']=w;u[model+'_error_db']=w-d
                if official:
                    a,b=[budget[v,i,scope] for v in TAGS]
                    diff=float(b['total_db'])-float(a['total_db'])
                    u.update(additive_delta_db=diff,additive_error_db=diff-d-dp)
                res.append(u)
    for u in res:
        if u['grid']=='F':
            v,=[s for s in res if s['grid']=='M' and s['scope']==u['scope'] and s['route_id']==u['route_id']]
            u['MF_total_delta_change_db']=u['whole_total_delta_db']-v['whole_total_delta_db']
    for t in 'MF':
        for scope in ['fund','guided']:
            take=[r for r in res if r['grid']==t and r['scope']==scope]
            assert len(take)==(11 if t=='M' else 5)
            a=dict(grid=t,scope=scope,n=len(take),whole_better=sum(r['whole_better'] for r in take),
               sign_changed=sum(r['sign_changed'] for r in take),
               less_db=[r['route_id'] for r in take if r['whole_total_delta_db']<0],
               more_db=[r['route_id'] for r in take if r['whole_total_delta_db']>=0])
            for metric in ['local_delta','whole_delta','history_effect','whole_total_delta','s28w_error','h28w_error',
                          'variable_k_error']+(['additive_error'] if official else [])+(['MF_total_delta_change'] if t=='F' else []):
                v=np.array([r[metric+'_db'] for r in take])
                a[metric+'_mean_db']=np.mean(v);a[metric+'_mae_db']=np.mean(abs(v));a[metric+'_max_abs_db']=max(abs(v))
            sums.append(a)
            print(t,scope,a['whole_better'],a['sign_changed'],np.round([a[k+'_mean_db'] for k in ['local_delta','whole_delta','history_effect','whole_total_delta']],7))
    exception=[]
    for row in PAIRS:
        if int(row['route_id'])==139:source=row['new_id']
    for t in ['M','F']:
        for scope in ['fund','guided']:
            k=scope+'_db';x=native[source,t];y=native[EID,t]
            a=by['Z2177',139,t];b=by['E139',139,t]
            exception.append(dict(route_id=139,grid=t,scope=scope,feasible_on_board=False,conflict_route=99,
                installed_id=source,trial_id=EID,F_local_db=float(x[k]),E_local_db=float(y[k]),
                F_whole_db=float(a[k]),E_whole_db=float(b[k]),F_minus_E_local_db=float(x[k])-float(y[k]),
                F_minus_E_whole_db=float(a[k])-float(b[k]),propagation_F_minus_E_db=.005*(float(a['length_mm'])-float(b['length_mm']))))
    assert len(res)==32 and len(sums)==len(exception)==4
    cwrite(BASE/'contrasts.csv',res);cwrite(BASE/'summary.csv',sums);cwrite(BASE/'counterfactual_139.csv',exception)
if __name__=='__main__':
    if '--replay' in sys.argv:
        score('--official' in sys.argv);sys.exit()
    w,items,g=design()
    if '--run' in sys.argv:
        nq.NROOT=S/Q
        q=S/'queues'/Q;q.mkdir(exist_ok=True,parents=True)
        if not (q/'limit.txt').exists():(q/'limit.txt').write_text('1')
        with (q/'lock').open('a+b') as f:
            if not f.tell():f.write(b'X');f.flush()
            f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
            nq.run(w,Q,15)
    if '--collect' in sys.argv or '--final' in sys.argv:collect(items,g,'--final' in sys.argv)
    if '--final' in sys.argv:score('--official' in sys.argv)

