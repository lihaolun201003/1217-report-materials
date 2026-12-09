"""Matched-seed comparisons over the common, audited native geometry bank."""
import itertools, time
from collections import defaultdict
from study import *
from proxy import graph,SEEDS,SA
from validate import VAL,materialize
BANK=ROOT/'04_joint_geometry_optimization'
EX=ROOT/'05_angle_constraint_experiments'
ANGLES=(5,10,15,20,30,40,45,60)
def soft(angles):
    return sum(.10*(max(0,45-x)/40)**2 for x in angles) # board sum, two directions
def issues(name):
    check=read(VAL/('all_options_'+name)/'engineering/validation.json')
    return {int(v[k]) for v in check['violations'] if v['kind']!='flat_arc_radius_not_r15' for k in ('route_id','other_route') if v.get(k)}
def basis(name):
    book=read(BANK/f'{name}_bank.json')
    bad=issues(name)
    moves=[m for m in book['moves'] if m['id'] not in bad]
    base=np.load(geom_path(name).parent/'budget.npy')
    orig=sorted(read(geom_path(name))['routes'],key=lambda r:r['route_id'])
    old=np.array([r['target_layer'] for r in orig])
    idx=np.array([m['id']-1 for m in moves])
    new=np.array([m['route']['target_layer'] for m in moves])
    theta,mask=graph(orig)
    mat=np.zeros_like(theta)
    prior=read(ROOT/'02_weighted_conflict_graph'/f'{name}_chord.json')['sub5_chord_prior_db']
    a,b=np.where(np.triu(mask,1))
    mat[a,b]=[cross(float(v))[0] if v>=5 else prior for v in theta[a,b]]
    mat+=mat.T.copy()
    delta=np.zeros((len(moves),1024))
    for j,m in enumerate(moves):
        for k,c in m['changes'].items():delta[j,int(k)-1]=c
    up=delta.sum(1)
    # Exact chord energy is quadratic in binary choices; store its interaction
    # coefficients so a flip only inspects its adjacent vertices.
    linears=[]; pairwise=[]; constants=[]
    u=np.array([sum(intrinsic(m['route'])[:3])-base[m['id']-1,:3].sum() for m in moves])
    for W in (mask.astype(float),mat):
        linear=np.array([sum(W[i]*(old==k))-sum(W[i]*(old==old[i])) for i,k in zip(idx,new)])
        H=W[np.ix_(idx,idx)]*((new[:,None]==new).astype(int)-(new[:,None]==old[idx]).astype(int)-(old[idx,None]==new).astype(int)+(old[idx,None]==old[idx]).astype(int))
        np.fill_diagonal(H,0)
        linears.append(linear);pairwise.append(H)
        constants.append(np.triu(W*(old[:,None]==old),1).sum())
    events=rows(geom_path(name).parent/'crossing_events.csv')
    degrees=np.array([float(e['angle_deg']) for e in events])
    return dict(moves=moves,base=base,delta=delta,up=up,linear=linears,H=pairwise,c=constants,u=u,oldangles=degrees,n0=len(degrees),dn=np.array([len(m['new_angles'])-len(m['old_angles']) for m in moves]),ds=np.array([soft(m['new_angles'])-soft(m['old_angles']) for m in moves]),excluded=sorted(bad),name=name)
def execute(s,mode,seed,theta=5,steps=768,pilot=False):
    then=time.perf_counter(); rng=np.random.default_rng(seed)
    moves=s['moves']; n=len(moves); base=s['base'][:,:4].sum(1)
    flag=np.zeros(n,dtype=bool)
    nb=int(sum(s['oldangles']<theta))
    change=np.array([sum(x<theta for x in m['new_angles'])-sum(x<theta for x in m['old_angles']) for m in moves])
    least=nb+np.minimum(change,0).sum()
    rec=dict(start=s['name'],mode=mode,seed=seed,theta=theta,steps=steps,pilot=pilot,option_count=n,excluded_options=s['excluded'])
    if least>0:
        return dict(**rec,status='no_feasible_state_in_bank',unavoidable_events=int(least))
    if nb:flag[change<0]=True
    def values(f):
        total=base+f@s['delta']
        E0=s['c'][0]+f@s['linear'][0]+.5*f@s['H'][0]@f
        E1=s['c'][1]+f@s['linear'][1]+.5*f@s['H'][1]@f
        E2=base.sum()-s['base'][:,3].sum()+f@s['u']+2*E1
        return total,E0,E1,E2
    def score(f):
        tot,e0,e1,e2=values(f)
        if mode in ('P0','P1','P2'):return {'P0':e0,'P1':e1,'P2':e2}[mode]
        if mode=='A':return s['n0']+f@s['dn']
        if mode=='D':return tot.sum()+f@s['ds']+soft(s['oldangles'])
        if mode=='tail95':return tot.sum()+1024*np.percentile(tot,95)
        if mode=='tailmax':return tot.sum()+1024*max(tot)
        return tot.sum()
    # Exact single- and two-route increments for the linear physical objective.
    def gain(f,inds):
        sign=1-2*f[inds].astype(int)
        if mode in ('P0','P1','P2'):
            t=0 if mode=='P0' else 1
            H=s['H'][t]
            d=sign@(s['linear'][t][inds]+H[inds]@f)
            if len(inds)==2:d+=sign[0]*sign[1]*H[inds[0],inds[1]]
            return 2*d+sign@s['u'][inds] if mode=='P2' else d
        if mode in ('tail95','tailmax'):
            other=f.copy();other[inds]=~other[inds]
            return score(other)-score(f)
        cost=s['dn'] if mode=='A' else s['up']+s['ds'] if mode=='D' else s['up']
        return sign@cost[inds]
    pilots=[abs(gain(flag,np.array([i]))) for i in range(n)]
    nonzero=[x for x in pilots if x>1e-9]
    temp=(float(np.median(nonzero)) if nonzero else 1.)/-math.log(.60)
    now=best=score(flag); best_at=0; best_state=flag.copy(); accepted=0; hist=[]
    for t in range(1,steps+1):
        inds=rng.choice(n,size=2 if t%5==0 else 1,replace=False)
        trial_bad=nb+flag@change+sum((1-2*flag[inds].astype(int))*change[inds])
        T=temp*.002**(t/steps)
        if trial_bad==0:
            d=gain(flag,inds)
            if d<=0 or rng.random()<math.exp(-d/T):
                flag[inds]=~flag[inds];accepted+=1;now+=d
                if now<best-1e-9:
                    best,best_at,best_state=now,t,flag.copy()
        if t%64==0 or t==steps:
            assert abs(score(flag)-now)<1e-7
            total,e0,e1,e2=values(flag)
            hist.append(dict(step=t,energy=now,best=best,temperature=T,mean_db=total.mean(),actual_events=int(s['n0']+flag@s['dn']),proxy_count=e0,proxy_cross_db=2*e1/1024,proxy_joint_db=e2/1024,route_ids=[m['id'] for m,f in zip(moves,flag) if f]))
    selected=[m['id'] for m,on in zip(moves,best_state) if on]
    total,_,_,_=values(best_state)
    return dict(**rec,status='searched',accepted=accepted,acceptance_rate=accepted/steps,temperature0=temp,energy_best=best,best_step=best_at,seconds=time.perf_counter()-then,route_ids=selected,mean_db=total.mean(),events=int(s['n0']+best_state@s['dn']),p95_db=np.percentile(total,95),max_db=max(total),history=hist)
def run(name,pilot=False):
    s=basis(name); dest=EX/('pilot' if pilot else 'runs');dest.mkdir(parents=True,exist_ok=True)
    modes=[('P0',5),('P1',5),('P2',5),('A',5),('B',5),('D',5),('C',45),('tail95',5),('tailmax',5)]
    if not pilot:modes.extend(('scan',x) for x in ANGLES if x not in (5,45))
    for mode,theta in modes:
        for seed in (SEEDS[:1] if pilot else SEEDS):
            file=dest/f'{name}_{mode}_{theta}_{seed}.json'
            result=execute(s,mode,seed,theta,64 if pilot else 768,pilot)
            save(file,result)
    # Decode the unrestricted height annealer through this common finite set of
    # feasible options; unmatched labels retain their original 3-D geometry.
    for file in sorted(SA.glob(name+'_E*.json')):
        d=read(file)
        orig={r['route_id']:r for r in read(geom_path(name))['routes']}
        on=np.array([abs(m['route']['target_z_mm']-d['z'][m['id']-1])<1e-9 and m['route']['target_layer']!=orig[m['id']]['target_layer'] for m in s['moves']])
        tot=s['base'][:,:4].sum(1)+on@s['delta']
        save(dest/(file.stem+'_decoded.json'),dict(start=name,mode='decoded_'+d['objective'],seed=d['seed'],status='searched',route_ids=[m['id'] for m,v in zip(s['moves'],on) if v],mean_db=tot.mean(),requested_changed_labels=sum(abs(orig[i+1]['target_z_mm']-z)>1e-9 for i,z in enumerate(d['z'])),realized_changed_labels=int(on.sum()),events=int(s['n0']+on@s['dn']),p95_db=np.percentile(tot,95),max_db=max(tot),theta=5))
    if not pilot:
        # Construct a checkable count/loss tradeoff witness with >1283 crossings.
        on=s['up']<0
        if s['n0']+on@s['dn']<=1283:
            choices=sorted([i for i in range(len(on)) if not on[i] and s['dn'][i]>0],key=lambda i:s['up'][i]/s['dn'][i])
            for i in choices:
                on[i]=True
                if s['n0']+on@s['dn']>1283:break
        tot=s['base'][:,:4].sum(1)+on@s['delta']
        save(dest/f'{name}_witness.json',dict(start=name,mode='count_witness',seed=0,status='searched',route_ids=[m['id'] for m,v in zip(s['moves'],on) if v],mean_db=tot.mean(),events=int(s['n0']+on@s['dn']),p95_db=np.percentile(tot,95),max_db=max(tot),theta=5))
if __name__=='__main__':
    for pilot in [True,False]:
        for name in sys.argv[1:] or ['G4','variable_radius','G6','G7']:run(name,pilot)

