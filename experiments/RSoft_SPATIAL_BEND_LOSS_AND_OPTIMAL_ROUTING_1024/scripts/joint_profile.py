"""Check the native profile and solve de-embedded segmentation tests.
A seam is the common endpoint of two *graded* segments above ONE physical core.
Reproduce the distinct passive-chord failure with xt_turns instead.
"""
from study_jobs import *
from xt_native import execute_aux
from postbeam import CV,read_field
from collections import Counter
k=1/15000.
def interfaces(devices):
    for name,m in devices.items():
        z=100.
        for i,(p,q) in enumerate(zip(m['sequence'],m['sequence'][1:])):
            z+=p[0]
            if all(math.hypot(*t[1:])>1.e-13 for t in (p,q)):
                yield name,z,i,p[1:],q[1:]
def cases():
    db,core=selection()
    d={}
    for tag in ['straight','same','reverse','orthogonal','oblique','single']:
        a=[k,0]
        b=dict(straight=[0.,0.],same=a,reverse=[-k,0.],orthogonal=[0.,k],oblique=[k*.8,k*.6],single=a)[tag]
        s=[[400.,*a],[400.,*b]] if tag!='single' else [[800.,*a]]
        d[tag]=s,500.,a,b
    rows=[]
    for tag,z,i,u,v in interfaces(db):
        r=dict(id=tag,joint=i,z_um=z,priority=tag in core,angle_deg=math.degrees(math.atan2(abs(u[0]*v[1]-v[0]*u[1]),np.dot(u,v))))
        for name in ['C','M','F','U','X','dz025']:
            dz=CONFIGS[name]['dz']
            r['distance_to_'+name+'_node_um']=abs(z-dz*round(z/dz))
            r['distance_to_'+name+'_half_um']=abs(z-dz*(.5+round(z/dz-.5)))
        rows.append(r)
        if tag in core[:5] or min(r['distance_to_'+name+'_node_um'] for name in ['M','F','dz025'])<=.002:
            d[f'{tag}_{i}']=db[tag]['sequence'],z,u,v
    cwrite(CV/'joint_locations.csv',rows)
    return d
def index(tag,seq,z,u,v,scope,offset):
    deck=job(tag,seq,'M')['design'].encode()
    cut=z+offset
    args=['index_profile=1',f'domain_min={cut:.10f}',f'domain_max={cut:.10f}','slice_display_mode=DISPLAY_CONTOURMAPXY']
    w,m=execute_aux('index_'+tag,deck,dict(case=tag,z_um=z,offset=offset),args=args,expected=['out.ipf'],label='joint_index')
    assert m['success']
    x,y,n,t=read_field(w/'out.ipf')
    xx,yy=np.meshgrid(x,y)
    outer=(abs(xx)>3.501)|(abs(yy)>3.501)
    M=np.column_stack([np.ones(outer.sum()),xx[outer],yy[outer]])
    b,gx,gy=np.linalg.lstsq(M,n[outer],rcond=None)[0]
    n0=n-gx*xx-gy*yy
    f=np.array([gx,gy])/(-1.503)
    opts=dict(before=u,after=v,average=.5*np.add(u,v),sum_both=np.add(u,v),neither=[0,0])
    dist={key:np.linalg.norm(f-val)/k for key,val in opts.items()}
    best=min(dist,key=dist.get)
    assert abs(t-cut)<.1 and abs(b-1.5)<.000003
    assert abs(n0[len(y)//2,len(x)//2]-1.5065)<.00001
    return dict(case=tag,section=scope,requested_um=cut,actual_um=t,offset_um=offset,estimated_kx_mm=f[0]*1000,
                estimated_ky_mm=f[1]*1000,closest=best,relative_error=dist[best],err_left=dist['before'],
                err_right=dist['after'],err_mean=dist['average'],err_sum=dist['sum_both'],background=b,center=n0[len(y)//2,len(x)//2],
                path=w.relative_to(S).as_posix(),index_sha=sha(w/'out.ipf'))
def trans(seq,tag,key,tier):
    raw=job(tag,seq,tier)['design'].encode()
    dz=CONFIGS[tier]['dz']
    w,m=execute_aux('split_'+tag,raw,dict(case=tag,seam=key,tier=tier),args=[f'monitor_step_size={dz}'],label='joint_index')
    assert m['success']
    v=np.loadtxt(w/'out.mon',skiprows=5)
    assert v[0,1]>.9999 and abs(v[-1,0]-1000)<.01 and v.shape[1]==8
    return v,w
def main():
    db=cases()
    out=[]
    for tag,(seq,z,u,v) in db.items():
        off=[('at',0.)]
        if tag not in ['single','same','straight','reverse','orthogonal','oblique']:
            off.extend([('near_full',round(z)-z),('near_half',math.floor(z)+.5-z)])
            if abs(z*4-round(z*4))<.009:off.append(('near_quarter',round(z*4)/4-z))
        elif tag!='single':
            off.extend([('left',-.01),('right',.01)])
        for scope,h in off:out.append(index(tag,seq,z,u,v,scope,h))
        cwrite(CV/'joint_index.csv',out)
        print(tag,[(r['section'],r['closest'],round(float(r['relative_error']),4)) for r in out if r['case']==tag],flush=True)
    results=[]
    for tier in ['M','F']:
        for tag in ['single','same','reverse','orthogonal','oblique']:
            seq,z,u,v=db[tag]
            measurements={}
            for shift in ([0.] if tag in ['single','same'] else [0.,-.01,.01]):
                s=[p.copy() for p in seq]
                s[0][0]+=shift;s[-1][0]-=shift
                a,p=trans(s,tag,shift,tier)
                measurements[shift]=a
                if tag=='single':continuous=a
                diff=continuous if tag=='same' else measurements[0.]
                def dbdelta(f):return -10.*math.log10(f(a)/f(diff))
                results.append(dict(case=tag,tier=tier,joint_shift_um=shift,
                       ref='single' if tag=='same' else 'unshifted',
                       delta_fund_db=dbdelta(lambda r:r[-1,1]/r[0,1]),
                       delta_guided_db=dbdelta(lambda r:r[-1,[1,3,4]].sum()/r[0,[1,3,4]].sum()),
                       max_P0_diff=np.max(abs(a[:,1]-diff[:,1])),final_P0=a[-1,1],input_P0=a[0,1],
                       path=p.relative_to(S).as_posix(),monitor_sha=sha(p/'out.mon')))
                print(tier,tag,shift,results[-1]['delta_fund_db'],flush=True)
                cwrite(CV/'joint_field.csv',results)
if __name__=='__main__':main()
