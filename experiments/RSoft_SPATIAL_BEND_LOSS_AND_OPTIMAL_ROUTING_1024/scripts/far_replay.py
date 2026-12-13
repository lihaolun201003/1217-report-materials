"""All 1023 incident routes on selected receivers, without a screen.
Primary input is the 3D line-arc interchange. No fitted parameters or neighbor
lists. The 200 um test is a sensitivity diagnostic for extremely low pressures.
"""
from exposure_replay import *
import psutil
D=E/'receiver_audit'
STUDY={'Z1778':[324,391,178,1],'Z2177':[367,196,403]}
def envelope():
    with np.load(E/'kernel.npz') as f:
        gamma=f['gamma'][:2]
        radius=np.max(np.hypot(f['X'],f['Y']))
    table=cread(E/'fine_shells.csv')
    r=np.array([float(v['lower_um']) for v in table])
    k=np.array([[float(v[m+'_upper']) for v in table] for m in ['fund','odd']])
    assert len(gamma)==2 and r[-1]==140 and np.max(np.diff(k,axis=1))<=0
    # For |w|<=a, s>=s0, |su-w| grows at a rate >=sqrt(1-(a/s0)^2).
    # The K0 integral then contracts each positive interval upper endpoint.
    # At 140 um all lower endpoints are zero, so the whole response box
    # fits inside the old box scaled by this factor (including D4 correction).
    slope=gamma*np.sqrt(1-(radius/140.)**2)
    assert radius<10
    return r,k,slope

def full_pair(x,y,r,k,slope,h):
    u=np.array([.5-np.sqrt(.15),.5,.5+np.sqrt(.15)])
    w=np.array([5.,8.,5.])/18.
    total=np.zeros((4,2));near=np.inf
    for s in x:
        count=max(1,int(np.ceil(s.L/h)));l=s.L/count
        for n in range(0,count,14000):
            t=l*(np.arange(n,min(n+14000,count))[:,None]+u)
            p=s.point(t.ravel())
            d=np.sqrt(np.minimum.reduce([other.gap2(p) for other in y]))
            near=min(near,min(d))
            assert min(d)>r[0]
            for index in range(2):
                g=np.interp(d,r,k[index])
                # All tails strictly positive. Avoid charging a missing
                # interaction the same as a zero physical coupling.
                def integrate(v):return l*np.sum(v.reshape(-1,3)@w)
                total[0,index]+=integrate(np.maximum(g,np.interp(100.,r,k[index])))
                total[1,index]+=integrate(g)
                total[2,index]+=integrate(g*np.exp(-slope[index]*np.clip(d-140.,0.,60.)))
                total[3,index]+=integrate(g*np.exp(-slope[index]*np.clip(d-140.,0.,120.)))
    assert np.all(total>0) and np.diff(total,axis=0).max()<=1e-14
    return (total**2)@np.array([.99,.01]),near

def run(tag,victim,step):
    D.mkdir(exist_ok=True,parents=True)
    path=D/f'{tag}_{victim}_{step}.csv'
    if path.is_file():
        rows=cread(path)
        assert len(rows)==1023 and [int(r['source']) for r in rows]==[i for i in range(1,1025) if i!=victim]
        return rows
    r,k,slope=envelope()
    with gzip.open(G/(tag+'_line_arc.json.gz'),'rt',encoding='utf-8') as f:data=json.load(f)['routes']
    y=items(data[victim-1]);assert data[victim-1]['route_id']==victim and len(data)==1024
    out=[];start=time.monotonic()
    for i,v in enumerate(data,1):
        assert v['route_id']==i
        if i==victim:continue
        val,d=full_pair(items(v),y,r,k,slope,step)
        out.append(dict(board=tag,source=i,receiver=victim,step_um=step,sampled_min_um=d,
              **{'q'+str(limit):p for limit,p in zip([100,140,200,260],val)}))
        if len(out)%256==0:print(utc(),tag,victim,step,len(out),'elapsed',round(time.monotonic()-start),flush=True)
    cwrite(path,out)
    return out

def evaluate(tag,j,step,rows):
    q=cread(E/f'{tag}_cutoff_receivers.csv')[j-1]
    a=cread(E/f'{tag}_channels.csv')[j-1]
    assert all(int(o['receiver'])==j for o in [q,a])
    out=[]
    for k in [100,140,200,260]:
        vals=np.array([float(v['q'+str(k)])for v in rows])
        i=int(vals.argmax());s=int(rows[i]['source'])
        X=dict(board=tag,receiver=j,step_um=step,cutoff_um=k,incoming=len(rows),highest_source=s,
               pair_db=db(max(vals)),sum_db=db(math.fsum(vals)),main_share=max(vals)/math.fsum(vals))
        if k==100:X.update(lower_db=float(a['lower_db']),upper_db=float(a['inbound_db']))
        if k>100:X.update(lower_db=float(q['lower_db']),upper_db=float(q['upper_db']))
        X['outside_db']=max(X['lower_db']-X['sum_db'],X['sum_db']-X['upper_db'],0.)
        out.append(X)
    return out

def audit():
    records=[]
    for tag,ids in STUDY.items():
        for j in ids:
            last=None
            for h in [32,8,2]:
                a=evaluate(tag,j,h,run(tag,j,h))
                records+=a
                if last:
                    for y,z in zip(a,last):
                        y['sum_change_db']=y['sum_db']-z['sum_db']
                        y['pair_change_db']=y['pair_db']-z['pair_db']
                cwrite(D/'all_results.csv',records)
                print(utc(),tag,j,h,np.round([v['sum_db'] for v in a],7),'miss',max(v['outside_db'] for v in a),flush=True)
                if last and max(v['outside_db'] for v in a)<1.e-5 and max(abs(v['sum_change_db']) for v in a)<.003:break
                last=a
            assert max(v['outside_db'] for v in a)<1.e-5,(tag,j,h,a)
            for v in a:v.update(finest=True)
    cwrite(D/'all_results.csv',records)
if __name__=='__main__':
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    audit()

