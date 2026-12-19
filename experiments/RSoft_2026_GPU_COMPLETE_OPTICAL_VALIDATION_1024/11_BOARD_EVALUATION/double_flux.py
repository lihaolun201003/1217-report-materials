"""Real 4.5 mm contacts with a curved receiving guide. Conjugate and transpose the field identity back to the requested propagation direction."""
from board_base import *
from curved_faces import basis,sample,CONFIG,Full,MODE,SEM,table,get,norm,leggauss
import numpy as np,time
GE=JOB/'arc_geometry'
SETTINGS={'C':(5,7,82.,12,100.),'M':(8,11,106.,16,90.),'F':(11,16,132.,18,82.),'W':(9,15,154.,18,82.)}
SITES=(169,124)
def task(k):
    dep=['board_arc_geometry','board_arc_history_24','board_arc_history_28','board_arc_history_32','board_curved_faces_F']
    if k=='M':dep.append('board_double_flux_C')
    if k in ('F','W'):dep.extend(['board_double_flux_C','board_double_flux_M','board_double_flux_gate'])
    return ('double_flux_'+k,'double_flux.py',[k],['checks.json','compact.csv','balance.csv','stations.csv','surfaces.csv','operators.npz','sources.csv','catalog_items.json'],
        dict(lane='num',group='board_double_flux',limit=1,priority=19.81+list(SETTINGS).index(k)*.02,
             ram=628,timeout=23000,deps=dep))
def gate_job():
    return ('double_flux_gate','double_flux.py',['gate'],['checks.json','evidence.csv','sources.csv'],
        dict(lane='post',ram=203,priority=8.57,deps=['board_double_flux_M','board_double_flux_C']))
def gate():
    files=[Path(__file__)];views={}
    for k in ('C','M'):
        p=JOB/f'double_flux_{k}';files.extend(p/j for j in ('checks.json','task.json','compact.csv'))
        assert jread(p/'task.json')['state']=='COMPLETED'
        views[k]={r['source']:r for r in cread(p/'compact.csv')}
    rows=[]
    for src,c in views['C'].items():
        m=views['M'][src]
        ac=float(c['relative_operator_residual']);am=float(m['relative_operator_residual'])
        yc=float(c['relative_readout_residual']);ym=float(m['relative_readout_residual'])
        allowed=am<1.e-4 and ym<1.e-3 and am<=max(ac,1.e-6) and ym<=max(yc,1.e-5)
        rows.append(dict(source=src,C_operator=ac,M_operator=am,C_readout=yc,M_readout=ym,advance_F=allowed,
           note='A convergence trigger for the six-face identity only.',absolute_valid=False))
    cwrite('evidence.csv',rows);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(advance_F=all(r['advance_F']for r in rows),cases=len(rows),absolute_valid=False))
    print(rows,flush=True)
def hermitian(a):return a.conj().T
def amplitude(x):return db(float(norm(x)**2))
def run(k):
    if k in ('F','W'):assert jread(JOB/'double_flux_gate/checks.json')['advance_F']
    start=time.monotonic();setup=SETTINGS[k];k0='double_'+k;CONFIG[k0]=setup[:4]
    F=Full(table(MODE));geom,C=get('O2')
    operators={};output=[];slices=[];stations=[];short=[];files=[Path(__file__),HERE/'curved_faces.py',HERE/'flux_fields.py',
        HERE/'trace_geometry.py',HERE/'trace_operator.py',HERE/'board_base.py',MODE,SEM/'spectral.py',GE/'geometry.csv',GE/'task.json',
        JOB/'traj_geom_O2/curve.npz',JOB/'traj_geom_O2/task.json']
    refs={}
    for n in (24,28,32):
        p=JOB/f'arc_history_{n}';files.extend(p/f for f in ('task.json','states.npz','checkpoints.csv'));refs[n]=table(p/'states.npz')
    if k in ('F','W'):files.extend((JOB/'double_flux_gate'/f)for f in ('task.json','checks.json','evidence.csv'))
    for src in SITES:
        path=GE/f'pair{src}.json';files.append(path);r=jread(path);dst=r['receiver']
        code=f's{src}_';s0=r['s_ref_um'];t0=r['t_ref_um']
        idx=C.state(np.array([src]),np.array([s0]),True)[-1][0]
        P,H,K=basis(C,idx,s0)
        assert norm(K)<1.e-12 and C.pack[idx,1]==r['ia'][0]
        rx=P,H,C.pack[idx,2]-s0,C.pack[idx,3]-s0
        start_t=r['receiver_start_um'];stop_t=r['receiver_end_um'];cuts=[start_t,stop_t]
        joins=C.joins[dst];joins=joins[(joins>start_t)&(joins<stop_t)]
        assert len(joins)==int(src==124)
        # Keep the two minima separate in the volume bookkeeping.
        trace=np.array([float(v['dx_um'])for v in cread(GE/f'profile{src}.csv')]);files.append(GE/f'profile{src}.csv')
        t=refs[28][code+'t_um'];u=np.flatnonzero(np.diff(np.signbit(trace)));assert len(u)==2
        split=t[round(np.mean(u))];assert len(joins)==0 or split>max(joins)
        cuts=np.sort(np.r_[cuts,joins,split])
        assert min(np.diff(cuts))>100.
        nn=0;prev=None;last=None
        pieces=[]
        for part,(lo,hi) in enumerate(zip(cuts,cuts[1:])):
            j=C.state(np.array([dst]),np.array([.5*(lo+hi)]),True)[-1][0]
            assert C.pack[j,1]in r['ib']
            a,u0=sample(F,C,j,lo,t0,rx,k0,True,prev)
            b,u1=sample(F,C,j,hi,t0,rx,k0,True)
            jump=a['jump']
            check=0. if last is None else norm(a['normal']-last-jump,2)/max(norm(a['normal'],2),norm(last,2),1.e-45)
            if last is not None:assert check<1.e-5
            last=b['normal'];prev=C.pack[j,16:18]
            n=math.ceil((hi-lo)/setup[-1]);x,w=leggauss(setup[1])
            half=.5*(hi-lo)/n;ts=(lo+half*(1.+x[None,:]+2.*np.arange(n)[:,None])).ravel()
            ws=np.tile(half*w,n)
            both={h:np.zeros((3,3),complex)for h in ('bulk_source','bulk_receiver','curvature','lateral')}
            for i,(t1,dw)in enumerate(zip(ts,ws)):
                z,meta=sample(F,C,j,t1,t0,rx,k0)
                for h,v in z.items():both[h]+=v*dw
                nn+=1
                stations.append(dict(board='O2',source=src,receiver=dst,tier=k,part=part,coordinate='receiver',weight_um=dw,
                   source_station_um=meta['t_minus_t0_um']+s0,receiver_station_um=t1,**meta,absolute_valid=False))
                if nn%48==0:print(k,src,part,i+1,'of',len(ts),'elapsed',round(time.monotonic()-start,2),flush=True)
            # J(source,receiver) = J(receiver,source)^H, while i*core integrals change sign on conjugation.
            vals=dict(source_core=-hermitian(both['bulk_receiver']),receiver_core=-hermitian(both['bulk_source']),
              curvature=hermitian(both['curvature']),lateral=hermitian(both['lateral']),begin=hermitian(a['normal']),
              end=hermitian(b['normal']),jump=hermitian(jump))
            pieces.append(vals)
            slices.append(dict(board='O2',source=src,receiver=dst,tier=k,part=part,receiver_piece=int(C.pack[j,1]),
               lower_um=lo,upper_um=hi,nodes=len(ts),lower_center_gap_um=math.hypot(u0['relative_x_um'],u0['relative_y_um']),
               upper_center_gap_um=math.hypot(u1['relative_x_um'],u1['relative_y_um']),
               entry_norm=norm(a['normal'],2),exit_norm=norm(b['normal'],2),jump_norm=norm(jump,2),
               jump_replay=check,absolute_valid=False))
            print(k,src,'part',part,len(ts),'done',flush=True)
        main={h:sum(v[h] for v in pieces)for h in ('source_core','receiver_core','curvature','lateral','jump')}
        main.update(begin=pieces[0]['begin'],end=pieces[-1]['end'])
        for part,v in [(str(i),z)for i,z in enumerate(pieces)]+[('all',main)]:
            U=dict(v);U['endpoints']=U['end']-U['begin'];U['volume_gap']=U['source_core']-U['receiver_core']
            U['after_endpoints']=U['volume_gap']-U['endpoints'];U['after_lateral']=U['after_endpoints']-U['lateral']
            U['residual']=U['after_lateral']+U['curvature']+(U['jump']if part=='all'else 0.)
            U['balanced_source']=U['source_core']+U['begin']+U['curvature']+(U['jump']if part=='all'else 0.)
            U['balanced_receiver']=U['receiver_core']+U['end']+U['lateral']
            assert norm(U['balanced_source']-U['balanced_receiver']-U['residual'])<1.e-12
            for h,z in U.items():operators[code+part+'_'+h]=z
            scales=['source_core','receiver_core','curvature','lateral','begin','end']+(['jump']if part=='all'else[])
            scale=max(norm(U[h],2)for h in scales)
            for n,z in refs.items():
                f=z[code+'incident'][3400];R=z[code+'receiver_suffix'][3400]
                assert abs(z[code+'s_um'][3400]-s0)<.001 and abs(z[code+'t_um'][3400]-t0)<.02
                # Translate the remaining sub-nanometre station mismatch on the receive modes.
                R=R@np.diag(np.exp(1j*(F.d['beta']-z['carrier'])*(z[code+'t_um'][3400]-t0)))
                result={h:R@E@f for h,E in U.items()};den=max(norm(result[h]) for h in scales)
                row=dict(board='O2',source=src,receiver=dst,tier=k,part=part,level=n,reference='nearest isolated projections',
                   receiver_min_um=start_t,receiver_max_um=stop_t,receiver_split_um=split,relative_operator_residual=norm(U['residual'],2)/scale,
                   relative_readout_residual=norm(result['residual'])/den,relative_gap_no_balance=norm(result['volume_gap'])/den,
                   endpoint_gap_ratio=norm(result['endpoints'])/norm(result['volume_gap']),lateral_gap_ratio=norm(result['lateral'])/norm(result['volume_gap']),
                   curvature_gap_ratio=norm(result['curvature'])/norm(result['volume_gap']),jump_gap_ratio=norm(result['jump'])/norm(result['volume_gap'])if part=='all'else None,
                   absolute_valid=False)
                for h,E in result.items():
                    row[h+'_db']=amplitude(E);row[h+'_operator_norm']=norm(U[h],2)
                    operators[code+part+f'_h{n}_'+h]=E
                output.append(row)
                if part=='all'and n==28:
                    short.append(row)
                    print(k,src,'closure',row['relative_operator_residual'],row['relative_readout_residual'],'endpoint',row['endpoint_gap_ratio'],'curvature',row['curvature_gap_ratio'],flush=True)
    np.savez_compressed('operators.npz',**operators)
    cwrite('compact.csv',short);cwrite('balance.csv',output);cwrite('stations.csv',stations);cwrite('surfaces.csv',slices);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(cases=len(short),nodes=len(stations),points=sum(r['point_count']for r in stations),tier=k,settings=setup,
       max_operator_residual=max(r['relative_operator_residual']for r in short),
       max_readout_residual=max(r['relative_readout_residual']for r in short),elapsed_s=time.monotonic()-start,absolute_valid=False,
       basis='Integrate about the curved receiving centerline, retain the true straight emitter and map the matrix to the source-to-receiver direction.',
       identity='Exit minus entry plus signed lateral equals source core minus receiver core plus curvature and signed join jump.',
       limits='Frozen local isolated modal projection. Coincident centerline endpoints with native source-normal cuts, but planes here are receiver-normal. Does not include varying prefix/suffix along the aperture or determine absolute XT.'))
    jwrite('catalog_items.json',[dict(board='O2',section='real_structure',kind='double_volumes_'+k+'_'+p.split('.')[0],name=p,units='um, dB, complex amplitudes',
       scope='Two 4.5 mm physical windows, separate receiving tangent sections. Frozen isolated amplitudes at the closest station.',
       tier='scalar_finite_volume_identity',status='PARTIALLY_VALIDATED'if max(r['relative_operator_residual']for r in short)<1.e-4 else'UNCONVERGED',
       notes='Volume, radial faces, end surfaces, curvature residual and interface jump. The flux balance is not transmitted power.')
       for p in ['compact.csv','balance.csv','surfaces.csv','stations.csv','operators.npz']])
if __name__=='__main__':
    if sys.argv[1]=='gate':gate()
    else:run(sys.argv[1])
