"""Independent exact checker of the 32-scenario minimax result.
Requires NumPy for fast integer minima only. No field simulation, LP or MILP.
"""
from robust_form import *
import numpy as np
import hashlib

def verify(path,record=False):
    if not __debug__:raise RuntimeError('Assertions are required')
    t0=time.perf_counter()
    obj=read(path)
    assert obj['solution_sha256']==digest(D/'solution.json') and obj['reduction_sha256']==digest(D/'reduced.json')
    assert obj['root_sha256']==digest(D/'root_relaxation.json')
    ids,groups,rows,rhs=setup()
    sol=read(D/'solution.json')
    # Only claims for the maximum of rounded sums. First check the
    # candidate and its feasible status, then look for a strict improvement.
    state=read(D/'validation.json')
    assert state['experimental_geometry_pass'] and state['clearance']['pass_']
    assert state['solution_sha256']==digest(D/'solution.json')
    assert state['board_sha256']==digest(D/'routes_ramp.json')
    assert state['routes']==1024 and state['port_poses']==2048 and state['distinct_levels']==20
    assert state['lifts']==1778 and state['same_plane_crossings']==0 and state['min_3d_radius_mm']>=15-1.e-7
    source=read(ROOT.parent/'ZERO_CROSSING_1024/result/proof.json')
    saved=read(D/'routes_ramp.json')['routes']
    assert len(saved)==1024
    for i,(v,k) in enumerate(zip(saved,sol['selected_indices'])):
        value=hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
        assert value==source['domains'][i][k]['sha256']
    table=np.zeros((len(rows),len(ids)),np.int64)
    for i,row in enumerate(rows):
        for j,z in row.items():
            assert type(z)==int and abs(z)<10**11
            table[i,j]=z
    ceil=np.abs(table).max(axis=1).tolist()
    sizes=np.array(list(map(len,groups)))
    owner=np.repeat(np.arange(len(groups)),sizes)
    begin=np.cumsum(sizes)-sizes
    used=set();count=Counter();depth=0
    def bound(k,live,leaf):
        assert nat(k) and k<len(obj['prices'])
        values=obj['prices'][k]
        assert values and all(nat(i) and i<len(rows) and nat(w) and w>0 for i,w in values)
        # Verified int64 envelope for products and partial sums, then
        # arbitrary-precision Python totals (including the right hand side).
        capacity=sum(ceil[i]*w for i,w in values)
        assert capacity<2**63-1
        used.add(k)
        ix,w=zip(*values)
        v=np.array(w,np.int64)@table[list(ix)]
        best=np.minimum.reduceat(np.where(live,v,2**63-1),begin)
        assert int(best.max())<2**63-1
        raw=sum(map(int,best))-sum(rhs[i]*z for i,z in values)
        if leaf:
            assert raw>0,(k,raw)
            count['leaves']+=1
            return
        assert raw<=0
        # The minimum achievable residual if j is forced equals raw+v_j−best_i.
        if capacity<2**62 and -raw<2**62:
            shrunk=live & (v-best[owner]<=-raw)
        else:
            shrunk=live & np.array([int(x)-int(y)<=-raw for x,y in zip(v,best[owner])])
        assert np.logical_or.reduceat(shrunk,begin).all()
        count['tightens']+=1
        return shrunk
    def check(node,live,level):
        nonlocal depth
        depth=max(depth,level)
        count['states']+=1
        if count['states']%10000==0:print('verified',count['states'],'states',round(time.perf_counter()-t0,2),'s',flush=True)
        if nat(node):return bound(node,live,True)
        assert isinstance(node,list) and len(node) in [2,4]
        entry=node[0]
        if entry!=-1:live=bound(entry,live,False)
        if len(node)==2:return bound(node[1],live,True)
        _,j,yes,no=node
        assert nat(j) and j<len(live) and live[j]
        g=groups[owner[j]]
        assert live[g].sum()>=2
        left=live.copy();left[g]=False;left[j]=True
        right=live.copy();right[j]=False
        check(yes,left,level+1);check(no,right,level+1)
    check(obj['tree'],np.ones(len(ids),bool),0)
    assert count['states']==obj['number']==2*count['leaves']-1
    assert count['leaves']==obj['stats']['leaves'] and len(used)==len(obj['prices'])
    value=sol['max_delta_ndb']
    receipt=dict(board='R4',goal='minimize max_s sum_i (cost(i,s) - O0(i,s)) with every scenario peak <= its O0 peak',
        reference='O0',profiles=32,allowed_options=8318,lifts=1778,
        root_lower=read(D/'root_relaxation.json')['ceiling'],
        lower=value,upper=value,gap=0,denominator=1024*10**9,units='dB after division',
        proof=digest(path),certificate=path.name,solution=digest(D/'solution.json'),max_depth=depth,
        prices=len(used),**count)
    target=D/('verified_alternate.json' if path.name=='strict_bound.json.gz' else 'verified_minimax.json')
    if record:
        target.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf8',newline='\n')
    else:assert receipt==read(target)
    print('verified 32-scenario value',receipt,flush=True)
    return receipt
if __name__=='__main__':verify(D/('strict_bound.json.gz' if '--strong' in sys.argv else 'minimax_bound.json.gz'),'--record' in sys.argv)

