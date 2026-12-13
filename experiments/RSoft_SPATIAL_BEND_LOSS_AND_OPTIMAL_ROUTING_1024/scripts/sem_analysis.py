"""Isolate the effect of inter-block field history in one fixed solver.

The reference here is not the v3 hybrid budget. Both sides use identical GLL
modes, material parameters, boundary discretisation and longitudinal action.
No local crossing is added when forming the paired history difference.
"""
from sem_routes import *
from recipes import planar_index
from postbeam import NR
def read_level(level,tag):
    p=DEST/(level+'_'+tag+'.csv.gz')
    with gzip.open(p,'rt',encoding='utf-8') as f:
        for r in csv.DictReader(f):yield r

def on_axis(level,subset=None):
    # Independent straight and planar/vertical terms in the same coherent solver.
    c=CONFIGS[level]
    have=jread(CACHE/'controls'/(level+'.json'))
    identity=encode(c)
    assert have['identity']==identity
    catalog={}
    for row in have['records']:
        if row['id'].startswith('V') and row['id']!='V450minus':
            assert row['passed_reference']
            catalog[row['id']]=dict(id=row['id'],fund_db=row['fund_db'],guided_db=row['guided_db'],source='same_control')
    wanted={k for r in read_recipes(subset) for k in r['planar_ids']} if subset else None
    src=[r for r in cread(G/'planar_domains.csv') if wanted is None or r['group_id'] in wanted]
    src.sort(key=lambda r:(r['r_min']!='15.0',r['r_min']))
    sampler=Solver(c,cache=True,save_min=1)
    p=CACHE/'isolated'/level;p.mkdir(exist_ok=True,parents=True)
    w=S/'queues'/('isolated_'+level);w.mkdir(exist_ok=True,parents=True)
    t0=time.perf_counter();prev=0;done=0;cache=0
    with (w/'resource.csv').open('a',newline='') as f:
        for a in src:
            k=a['group_id'];r=p/(k+'.json')
            if time.monotonic()-prev>12:
                prev=time.monotonic();guard()
                csv.writer(f).writerow([utc(),psutil.cpu_percent(),psutil.virtual_memory().available/2**30,shutil.disk_usage(S).free/2**30,done,len(src),cache])
                f.flush()
                jwrite(w/'checkpoint.json',dict(utc=utc(),completed=done,total=len(src),active=[k],failed=[],pid=os.getpid()))
            if r.exists() and (v:=jread(r))['identity']==identity:
                assert v['seq']==a['sequence'];cache+=1;y=v['result']
            else:
                seq=[[1000*L,kx*.001,0.] for L,kx in json.loads(a['sequence'])]
                y=sampler.run(seq)
                jwrite(r,dict(identity=identity,id=k,seq=a['sequence'],result=y),None)
            assert abs(float(a['total_length_mm'])-y['length_um']/1000)<1.e-8
            catalog[k]=dict(id=k,fund_db=y['fund_db'],guided_db=y['guided_db'],source='same_planar_group')
            done+=1
            if done%1000==0:print(utc(),level,'isolated',done,len(src),cache,round(time.perf_counter()-t0,2),flush=True)
    assert done==len(src)
    jwrite(w/'checkpoint.json',dict(utc=utc(),completed=done,total=len(src),active=[],failed=[],pid=os.getpid()))
    return catalog

def by_route(level,targets,build=True):
    name=level+'_blocks'+('_'+targets[0] if len(targets)==1 else '')
    if build:
        cat=on_axis(level,targets)
        wanted={k for r in read_recipes(targets) for _,k in r['special']}
        for q in load('parts'):
            if q['id'] not in wanted:continue
            k=q['id']
            t=jread(output(level,q['seq_key']))
            assert t['identity']==encode(CONFIGS[level]) and q['seq_key']==t['seq_key']
            v=t['result'];cat[k]=dict(id=k,fund_db=v['fund_db'],guided_db=v['guided_db'],source='same_spatial_part')
        compress(name,list(cat.values()))
    else:
        cat={r['id']:r for r in read_level(level,name.split('_',1)[1])}
    out=[]
    for tag in targets:
        if (DEST/(level+'_'+tag+'.csv.gz')).exists():
            obs={r['route_hash']:r for r in read_level(level,tag)}
        else:
            obs={}
            for q in load(tag):
                a=jread(output(level,q['seq_key']))
                assert q['seq_key']==a['seq_key'] and a['identity']==encode(CONFIGS[level])
                obs[q['route_hash']]=a['result']
        for r in read_recipes([tag]):
            h=r['route_hash'];g=obs[h];L=r['length_mm']
            assert abs(float(g['length_um'])-L*1000)<.0001
            components=r['vertical_ids']+r['planar_ids']+[k for _,k in r['special']]
            v=dict(board=tag,route_id=r['route_id'],index=r['index'],route_hash=h,level=level,lifts=r['lifts'],
                   blocks=len(components),length_mm=L,propagation_db=L*.005,
                   crossing_excluded=tag in HIST,end_oddX=g['end_x'],end_oddY=g['end_y'],ref_fund=g['ref_fund'])
            for s in ['fund','guided']:
                c=s+'_db';a=math.fsum(float(cat[p][c]) for p in components);b=float(g[c])
                v.update({s+'_isolated_excess_db':a,s+'_continuous_excess_db':b,s+'_history_db':b-a,
                  s+'_without_crossing_db':b+.005*L,s+'_sum_without_crossing_db':a+.005*L})
            out.append(v)
    return out
def comparison(level,targets,build=True):
    data=by_route(level,targets,build)
    rows=[];src=[]
    for tag in targets:
        base=[r for r in data if r['board']==tag]
        assert len(base)==(9427 if tag=='LIB' else 1024)
        for s in ('fund','guided'):
            for g in ['all','single_block','two_or_more','four_or_more','eight_or_more']:
                filt={'single_block':lambda r:r['blocks']==1,'two_or_more':lambda r:r['blocks']>=2,
                     'four_or_more':lambda r:r['blocks']>=4,'eight_or_more':lambda r:r['blocks']>=8}
                group=base if g=='all' else [r for r in base if filt[g](r)]
                if not group:continue
                v=lambda k:np.array([r[s+'_'+k+'_db'] for r in group])
                diff=v('history');nom=v('sum_without_crossing');alt=v('without_crossing')
                assert abs(diff-(alt-nom)).max()<1.e-10
                i=np.argmax(abs(diff))
                q=dict(board=tag,level=level,scope=s,group=g,n=len(group),crossing_excluded=tag in HIST,
                    isolated_mean_db=nom.mean(),continuous_mean_db=alt.mean(),
                    isolated_p95_db=np.quantile(nom,.95),continuous_p95_db=np.quantile(alt,.95),
                    isolated_max_db=nom.max(),continuous_max_db=alt.max(),
                    worst_continuous_route=group[np.argmax(alt)]['route_id'],worst_isolated_route=group[np.argmax(nom)]['route_id'],
                    mean_history_db=diff.mean(),mean_abs_db=np.mean(abs(diff)),rmse_db=np.sqrt(np.mean(diff**2)),std_db=diff.std(),
                    min_change_db=diff.min(),max_change_db=diff.max(),p95_abs_db=np.quantile(abs(diff),.95),
                    largest_abs_db=abs(diff[i]),largest_abs_route=group[i]['route_id'],
                    above_005=int(np.sum(abs(diff)>.005)),above_050=int(np.sum(abs(diff)>.05)))
                rows.append(q)
                if g=='all':print(tag,s,'mean/continuous/history/p95 abs history',np.round([q[k] for k in ('isolated_mean_db','continuous_mean_db','mean_history_db','p95_abs_db')],6),flush=True)
    prefix=level+('_'+targets[0] if len(targets)==1 else '')
    compress(prefix+'_history',data)
    cwrite(DEST/(prefix+'_history_summary.csv'),rows)
    return data

def direct_check(levels):
    geometry=jread(G/'centerlines.json');rep=cread(G/'matched_endpoints.csv')
    native={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')} if (NR/'beam_pairs.csv').exists() else {}
    controls=route_plan(['parts',*FRONT[:3]],True)
    pairs=[];qc=[];by={}
    for level in levels:
        for q in controls:
            tag=q['tag'];k=q['id'];part=tag=='parts'
            id_=k if part else 'L'+tag+'_'+str(k)
            item=jread(output(level,q['seq_key']))
            assert item['identity']==encode(CONFIGS[level])
            obs=item['result']
            for s in ['fund','guided']:
                x=obs[s+'_db'];prop=.005*q['length_mm']
                row=dict(tag=tag,id=k,level=level,scope=s,excess_db=x,with_propagation_db=x+prop,
                         propagation_db=prop,ref_fund=obs['ref_fund'],hash=q['seq_key'])
                for t in (['M','F','U','X','direct22'] if part else ['route','routeF']):
                    if (id_,t) in native:
                        y=float(native[id_,t][s+'_db'])
                        row.update({t+'_db':y,'minus_'+t+'_db':x-y})
                if level!=levels[0]:
                    delta=x-by[levels[0],tag,k,s]['excess_db']
                    row['delta_from_'+levels[0]+'_db']=delta
                by[level,tag,k,s]=row;qc.append(row)
        for p in rep:
            i=int(p['route_id'])
            for s in ['fund','guided']:
                get=lambda t,k:by[level,t,k,s]['with_propagation_db']
                b=get('parts',p['new_id'])-get('parts',p['control_id'])
                z=get('Z2177',i)-get('Z2188',i)
                pairs.append(dict(level=level,scope=s,route_id=i,local_delta_db=b,continuous_route_delta_db=z,route_minus_local_db=z-b))
    cwrite(DEST/'nonreset_check.csv',qc)
    cwrite(DEST/'replacement_check.csv',pairs)
    return qc,pairs

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--level',default='s24w')
    p.add_argument('--tags',nargs='+',default=TAGS+['LIB'])
    p.add_argument('--reuse',action='store_true')
    p.add_argument('--direct',nargs='+')
    a=p.parse_args()
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    if a.direct:direct_check(a.direct)
    else:comparison(a.level,a.tags,not a.reuse)

