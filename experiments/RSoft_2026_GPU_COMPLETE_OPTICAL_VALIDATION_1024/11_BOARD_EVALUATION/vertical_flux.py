"""Single-minimum 476 -> 455. Check isolated-mode Green identity under an evolving modal projection."""
from board_base import *
from contact476 import record,project,GE,ANCHOR,Engine,lru_cache
from curved_faces import basis,sample,CONFIG,Full,MODE,SEM,table,get,norm,leggauss
from double_flux import SETTINGS,hermitian,amplitude
from moving_sample import simultaneous
from moving_states import derivatives
from types import SimpleNamespace
import numpy as np,time
def task(k):
    assert k in ('C','M')
    return ('vertical_flux_'+k,'vertical_flux.py',[k],
      ['checks.json','compact.csv','balance.csv','stations.csv','joins.csv','operators.npz','eigenbasis.csv','sources.csv','catalog_items.json'],
      dict(lane='num',group='board_double_flux',limit=1,priority=19.86+.02*int(k=='M'),ram=840,timeout=30000,
        deps=['board_contact476_values','board_traj_geom_Z1778','board_signed_gauge']+(['board_vertical_flux_C']if k=='M'else[])))
def geometry(C,r,straight,setup):
    """Receiver-normal planes. Their center positions coincide with the source-normal cuts on both layout centerlines."""
    s0,t0=r['source_anchor_um'],r['receiver_anchor_um']
    cuts=project(r,np.array(r['knots_um']),straight)
    z=cuts['z'];t=cuts['t']
    i=C.state(np.array([476]),np.array([s0]),True)[-1][0]
    P,H,K=basis(C,i,s0)
    assert norm(K)<1.e-12 and C.pack[i,1]==5
    line=P,H,C.pack[i,2]-s0,C.pack[i,3]-s0
    if straight:
        i=C.state(np.array([455]),np.array([t0]),True)[-1][0]
        p,B,K=basis(C,i,t0)
        assert norm(K)<1.e-12 and C.pack[i,1]==11
        v=C.pack[i].copy()
        v[2:4]=t[0],t[-1];v[4:7]=p+(t[0]-t0)*B[:,2];v[7:10]=B[:,2];v[10:13]=B[:,0];v[13:16]=B[:,1];v[16:]=0.
        C=SimpleNamespace(pack=np.atleast_2d(v))
    ref=[];ss=[];positions=[];slopes=[];weights=[]
    x,w=leggauss(setup[1])
    for m,(lo,hi) in enumerate(zip(t,t[1:])):
        i=0 if straight else int(C.state(np.array([455]),np.array([.5*(lo+hi)]),True)[-1][0])
        assert C.pack[i,1]==(11 if straight else 8+m)
        n=math.ceil((hi-lo)/setup[-1])
        hw=.5*(hi-lo)/n
        xx=np.r_[lo,(lo+hw*(1.+x[None,:]+2.*np.arange(n)[:,None])).ravel(),hi]
        ids=np.arange(len(positions),len(positions)+len(xx))
        ref.append((m,i,ids));positions.extend(xx);weights.extend(np.r_[0.,np.tile(w*hw,n),0.])
        for t1 in xx:
            p,B,K=basis(C,i,t1);A=H.T@B
            assert abs(A[1,0])<1.e-10 and min(A.diagonal())>.98
            ss.append(s0+(p-P)@H[:,2]);slopes.append(A[2,2])
        assert abs(ss[ids[0]]-cuts['s'][m])<1.e-6 and abs(ss[ids[-1]]-cuts['s'][m+1])<1.e-6
    ss,tt=np.array(ss),np.array(positions)
    check=project(r,ss-r['source_start_um'],straight)
    assert max(abs(tt-check['t']))<1.e-6
    return C,line,ref,ss,tt,np.array(slopes),np.array(weights)
def states(r,straight,b,eng,s,t,slope,base):
    s0,t0=r['source_anchor_um'],r['receiver_anchor_um']
    src=r['a'];rec=r['b']
    if straight:
        # Only the receiver suffix is used. Replace the vertical section with line of the same arc length, without moving the true downstream join.
        rec=dict(rec);seq=rec['sequence'];rec['sequence']=[*seq[:8],[sum(x[0] for x in seq[8:12]),0.,0.],*seq[12:]]
    f,Fp=derivatives(eng,src,np.r_[s,s0],'source')
    R,Rp=derivatives(eng,rec,np.r_[t,t0],'out')
    i=int(ANCHOR);u=base['incident'];z=base['receiver_suffix']
    err=max(norm(f[0]-u[0]),norm(f[-1]-u[i]),norm(R[-1]-z[i]),norm(f[-2]-u[-1]),norm(R[-2]-z[-1]))
    if not straight:err=max(err,norm(R[0]-z[0]))
    assert err<1.e-7,err
    # Numerical derivative check on a smooth part of each of the four pieces.
    pts=np.array([np.searchsorted(t,min(t)+a)for a in (107.,550.,1500.,3200.)])
    checks=[];eps=1.e-3
    for vals,prime,route,role,coef in [(s,Fp,src,'source',f),(t,Rp,rec,'out',R)]:
        g,_=derivatives(eng,route,np.r_[vals[pts]-eps,vals[pts]+eps],role)
        finite=(g[len(pts):]-g[:len(pts)])/(2.*eps)
        checks.append(norm(prime[pts]-finite)/max(1.e-30,norm(prime[pts])))
    assert max(checks)<1.e-4,checks
    d=b-eng.z.B
    phif=np.exp(-1j*(s[:,None]-s0)*d[None,:]);phiR=np.exp(1j*(t[:,None,None]-t0)*d[None,None,:])
    assert abs(eng.z.B-base['carrier'])<1.e-12
    fp=phif*(Fp[:-1]-1j*d[None,:]*f[:-1])*slope[:,None]
    rp=phiR*(Rp[:-1]+1j*d[None,None,:]*R[:-1])
    out=dict(s_um=s,t_um=t,ds_dt=slope,source_raw=f[:-1],suffix_raw=R[:-1],f=phif*f[:-1],R=phiR*R[:-1],
             fprime=fp,Rprime=rp,anchor_f=f[-1],anchor_R=R[-1],beta=b,carrier=eng.z.B)
    return out,err,max(checks)
def convert(z):
    return dict(source_core=-hermitian(z['bulk_receiver']),receiver_core=-hermitian(z['bulk_source']),
      curvature=hermitian(z['curvature']),lateral=hermitian(z['lateral']),normal=hermitian(z['normal']))
def contract(U,f,R):
    return np.einsum('nkj,nji,ni->nk',R,U,f,optimize=True)
def terms(D,weights,ref,joins,spec,evolve_source,evolve_suffix):
    """Compute full derivative product rule with the axial phases removed from both evolving weights."""
    f=spec['f']if evolve_source else np.broadcast_to(spec['anchor_f'],spec['f'].shape)
    R=spec['R']if evolve_suffix else np.broadcast_to(spec['anchor_R'],spec['R'].shape)
    V={h:contract(z,f,R)for h,z in D.items()}
    V['derivative_source']=contract(D['normal'],spec['fprime'],R)if evolve_source else np.zeros_like(V['normal'])
    V['derivative_receiver']=contract(D['normal'],f,spec['Rprime'])if evolve_suffix else np.zeros_like(V['normal'])
    pieces={}
    for m,i,ix in ref:
        lo,hi=ix[0],ix[-1]
        data={h:weights[ix]@y[ix] for h,y in V.items() if h!='normal'}
        data.update(begin=V['normal'][lo],end=V['normal'][hi],jump=R[lo]@joins[m]@f[lo])
        pieces[str(m)]=data
    all_data={h:sum(v[h]for v in pieces.values())for h in pieces['0']}
    all_data.update(begin=pieces['0']['begin'],end=pieces['3']['end']);pieces['all']=all_data
    return pieces
def expand(d,whole):
    x=dict(d)
    x['volume_gap']=x['source_core']-x['receiver_core']
    x['endpoints']=x['end']-x['begin']
    x['weight_derivative']=x['derivative_source']+x['derivative_receiver']
    x['remaining_after_endpoints']=x['volume_gap']-x['endpoints']
    x['remaining_after_lateral']=x['remaining_after_endpoints']-x['lateral']
    x['remaining_after_curvature']=x['remaining_after_lateral']+x['curvature']
    x['without_derivative']=x['remaining_after_curvature']+(x['jump'] if whole else 0.)
    x['residual']=x['without_derivative']+x['weight_derivative']
    x['balanced_source']=x['source_core']+x['begin']+x['curvature']+x['weight_derivative']+(x['jump'] if whole else 0.)
    x['balanced_receiver']=x['receiver_core']+x['end']+x['lateral']
    assert norm(x['balanced_source']-x['balanced_receiver']-x['residual'])<1.e-12
    return x
def run(k):
    start=time.monotonic();conf=SETTINGS[k];label='vertical_'+k;CONFIG[label]=conf[:4]
    files=[Path(__file__),*[HERE/f for f in ('board_base.py','contact476.py','trace_geometry.py','trace_operator.py','flux_fields.py','angular_basis.py',
       'moving_sample.py','moving_states.py','curved_faces.py','double_flux.py','angle_history.py','states.py')],
       MODE,SEM/'spectral.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',JOB/'traj_geom_Z1778/curve.npz',JOB/'traj_geom_Z1778/task.json',
       JOB/'signed_gauge/overlap.csv',JOB/'contact476_values/injection.csv',JOB/'contact476_values/task.json',
       *[GE/f for f in ('task.json','pair.json','joins.csv')]]
    outputs=[];rows=[];faces=[];stns=[];arrays={};baselines={}
    for n in (24,28,32):
        root=JOB/f'contact476_history_{n}';files.extend(root/f for f in ('task.json','states.npz','checks.json'))
        baselines[n]=table(root/'states.npz')
    r=record();F=Full(table(MODE));_,C=get('Z1778')
    eng=Engine(28);eng.z.get=lru_cache(maxsize=5)(eng.z.get)
    launch=baselines[28]['incident'][0];p0=float(norm(launch)**2);ratio=float(norm(launch[1:])**2)/p0
    assert abs(ratio-.006242084327351473)<1.e-12
    for straight in (False,True):
        key='control' if straight else 'real'
        C0,line,ref,s,t,slope,weight=geometry(C,r,straight,conf)
        spec,err,gradient=states(r,straight,F.d['beta'],eng,s,t,slope,baselines[28])
        common=dict(board='Z1778',source=476,receiver=455,tier=k,model=key,input_power=p0,input_odd_fraction=ratio,
                     launch_includes_suffix=False,launch_is_measured=False,anchor_replay=err,gradient_replay=gradient,absolute_valid=False)
        print(key,len(s),'anchor',err,'d/dt',gradient,flush=True)
        N=len(s)
        D={h:np.zeros((N,3,3),complex) for h in ('source_core','receiver_core','lateral','curvature','normal')}
        J=[];prev=None;t0=r['receiver_anchor_um']
        for m,i,ix in ref:
            for u in ix:
                if u in (ix[0],ix[-1]):
                    y,meta=sample(F,C0,i,t[u],t0,line,label,True,prev if u==ix[0]else None)
                    base=hermitian(y['normal']);D['normal'][u]=base
                    jump=hermitian(y['jump']);replay=0.
                    if u==ix[0]:
                        J.append(jump)
                        if m:
                            replay=norm(base-D['normal'][u-1]-jump,2)/max(norm(base,2),norm(D['normal'][u-1],2),1.e-40)
                            assert replay<1.e-4,replay
                    faces.append(dict(**common,part=m,side='entry'if u==ix[0]else'exit',index=u,s_um=s[u],t_um=t[u],
                         normal_norm=norm(base,2),jump_norm=norm(jump,2),jump_replay=replay,**meta))
                else:
                    y,meta=simultaneous(F,C0,i,t[u],t0,line,label)
                    if u==ix[len(ix)//2]:
                        vols,_=sample(F,C0,i,t[u],t0,line,label)
                        normz,_=sample(F,C0,i,t[u],t0,line,label,True)
                        vols.update(normal=normz['normal'])
                        assert max(norm(vols[h]-y[h])for h in y)<1.e-13
                    for h,v in convert(y).items():D[h][u]=v
                    stns.append(dict(**common,part=m,index=u,s_um=s[u],t_um=t[u],weight_um=weight[u],cos_replay=abs(slope[u]-meta['cos_angle']),
                         slope_source=norm(spec['fprime'][u]),slope_receiver=norm(spec['Rprime'][u]),normal_norm=norm(D['normal'][u],2),**meta))
                if u%48==0:print(k,key,m,u,'of',len(s),'elapsed',round(time.monotonic()-start,2),flush=True)
            prev=C0.pack[i,16:18]
        J=np.array(J)
        arrays.update({key+'_'+h:v for h,v in dict(**D,**spec,weight=weight,jumps=J).items()})
        op={h:np.tensordot(weight,x,axes=(0,0))for h,x in D.items() if h!='normal'}
        op.update(begin=D['normal'][0],end=D['normal'][-1],jump=J.sum(axis=0),
                  derivative_source=np.zeros((3,3),complex),derivative_receiver=np.zeros((3,3),complex))
        basis_terms=tuple(op)
        op=expand(op,True)
        op_relative=norm(op['residual'],2)/max(norm(op[h],2)for h in basis_terms)
        arrays.update({key+'_op_'+h:x for h,x in op.items()})
        for n,ef,er in [(24,False,False),(28,False,False),(32,False,False),(28,True,False),(28,False,True),(28,True,True)]:
            uname=('moving_both' if ef and er else 'moving_source' if ef else 'moving_receiver' if er else 'frozen')
            now=dict(spec);mid=int(ANCHOR)
            if n!=28:
                now.update(anchor_f=baselines[n]['incident'][mid],anchor_R=baselines[n]['receiver_suffix'][mid])
            pieces=terms(D,weight,ref,J,now,ef,er)
            for part,p in pieces.items():
                x=expand(p,part=='all');scale=max(norm(x[h])for h in basis_terms if h!='jump'or part=='all')
                if uname=='frozen'and part=='all':
                    for h in x:assert norm(x[h]-now['anchor_R']@op[h]@now['anchor_f'])<1.e-10
                a=max(1.e-45,norm(x['volume_gap']))
                row=dict(**common,level=n,weights=uname,part=part,operator_residual_whole=op_relative,relative_readout_residual=norm(x['residual'])/scale,
                      relative_without_derivative=norm(x['without_derivative'])/scale,relative_bulk_gap=norm(x['volume_gap'])/scale,
                      endpoint_gap_ratio=norm(x['endpoints'])/a,lateral_gap_ratio=norm(x['lateral'])/a,
                      curvature_gap_ratio=norm(x['curvature'])/a,derivative_gap_ratio=norm(x['weight_derivative'])/a,
                      jump_gap_ratio=norm(x['jump'])/a if part=='all'else None)
                for h,v in x.items():
                    row[h+'_db']=amplitude(v)
                    arrays[f'{key}_{part}_{n}_{uname}_{h}']=v
                rows.append(row)
                if part=='all'and n==28:
                    outputs.append(row)
                    print(k,key,uname,'operator',op_relative,'readout',row['relative_readout_residual'],'without d',row['relative_without_derivative'],flush=True)
    assert norm(arrays['real_source_raw'][0]-arrays['control_source_raw'][0])<1.e-8
    np.savez_compressed('operators.npz',**arrays)
    cwrite('compact.csv',outputs);cwrite('balance.csv',rows);cwrite('stations.csv',stns);cwrite('joins.csv',faces)
    cwrite('eigenbasis.csv',eng.log.values());cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(tier=k,settings=conf,nodes=len(stns),faces=len(faces),point_count=sum(v['point_count']for v in stns+faces),
        absolute_valid=False,max_operator_residual=max(x['operator_residual_whole']for x in outputs),
        max_readout_residual=max(x['relative_readout_residual']for x in outputs),max_gradient_replay=max(x['gradient_replay']for x in outputs),
        elapsed_s=time.monotonic()-start,entry_power=p0,entry_odd_fraction=ratio,launch_is_measured=False,launch_includes_suffix=False,
        launch='Guided part of isolated h28w 476 at s=139216.382169 um relative to its unit input. No experimental or material-loss data, receiver operator or unbound term in this launch.',
        control='Extend the last straight of 455 upstream at constant height. Both samples share the final 455 suffix and the actual source route.',
        weighting='Separate frozen, source only, receiver only and joint station-dependent modal projections. The h24w and h32w checks use only the anchor projections, not alternative propagated launches.',
        balance='Exit minus entry plus lateral equals source core minus receiver core plus curvature, one-sided joins, and the integrated derivative of both modal weights.',
        limits='Receiver-normal scalar template, no material attenuation. This balance tests the integral identity, not absolute port power or a physical correction.'))
    jwrite('catalog_items.json',[dict(board='Z1778',section='real_structure',kind='vertical_balance_'+k+'_'+f.split('.')[0],name=f,units='um, dB, complex amplitudes',
        scope='Single-minimum 476 to 455 and artificial upstream extension. Receiver-normal integration of local templates.',
        tier='scalar_finite_volume_identity',status='PARTIALLY_VALIDATED'if max(x['relative_readout_residual']for x in outputs)<1.e-3 else 'UNCONVERGED',
        notes='No measured launch, no material-loss model and no absolute XT.')for f in ('compact.csv','balance.csv','stations.csv','joins.csv','operators.npz')])
if __name__=='__main__':run(sys.argv[1])
