"""Transfer across co-propagating sections, including coherent histories and post-route readout.

No total endpoint prediction is made. All input and outgoing 3-mode vectors use the
nominal propagation axes on their own physical route. For different paths to the
same receiver the reference plane and mode basis are identical.
"""
from board_base import *
from collections import defaultdict
import numpy as np
from sem_forward import CONFIGS,root
from sem_check import encode
from scipy import linalg
from functools import lru_cache
SECTIONS=JOB/'sections';LOCAL=JOB/'local_green'
VECTOR=OLDXT/'modal/femsim/sections'
TEMP=JOB/'loss_v3b'
N=1024

def mag(x):
    return float(np.linalg.norm(x)**2)
def cp(x):
    return np.column_stack([x.real,x.imag]).tolist()
def strbool(s):return s is True or s=='True'
def _d(z):
    return db(float(z)) if float(z)>0 else None
def fem_ranges(t):
    a=np.linalg.svd(t,compute_uv=False)
    return dict(x_db=db(mag(t[:,0])),y_db=db(mag(t[:,1])),
       incoherent_xy_db=db(mag(t)/2),max_db=db(a[0]**2),min_db=db(a[-1]**2))
def modes_at(n,tag,cache):
    filename=OLDXT/f'modal/incident/{tag}_{n}_events.csv'
    if not filename.exists():return {}
    cache.append(filename)
    return {(int(r['source']),int(r['victim']),round(float(r['entry_mm']),6)):r for r in cread(filename)}
def table(path):
    with np.load(path,allow_pickle=False) as z:
        return {k:z[k] for k in z.files}
def check_incident(state,dim,files):
    """Straight-guide functional evaluated in the full radiating basis."""
    path=RAWOLD/'spectral/factors'/CONFIGS[f's{dim}w'].slug()/(uid((0.,0.))[:24]+'.npz')
    if not path.exists():return None
    files.append(path)
    with np.load(path,allow_pickle=False) as z:
        assert np.max(abs(z['k']))==0.
        U=state['mode_vectors']@z['V'];W=z['inv'];w=z['w']
    E=state['input_state']@W.T
    return U,E,np.stack([w,root(w,float(state['carrier_um_inv']))])

def compile_events(dim,subfolder,alt=None):
    folder=JOB/subfolder
    files=[Path(__file__),HERE/'board_base.py',SECTIONS/'events.csv',SECTIONS/'outside_domain.csv',
         LOCAL/'operators.npz',LOCAL/'local_coefficients.csv',folder/'states.npz',folder/'qualification.json',
         VECTOR/'conditional.csv',VECTOR/'operators.npz',SCRIPTS/'sem_forward.py']
    state=table(folder/'states.npz');green=table(LOCAL/'operators.npz')
    quality=jread(folder/'qualification.json')
    assert quality['s_hash']==encode(CONFIGS[f's{dim}w']) and quality['h_hash']==encode(CONFIGS[f'h{dim}w'])
    sections=cread(SECTIONS/'events.csv')
    cv=cread(LOCAL/'local_coefficients.csv')
    assert len(cv)==len(sections)==len(green['event'])
    idin={str(k):i for i,k in enumerate(state['prefix_keys'])}
    idout={str(k):i for i,k in enumerate(state['suffix_keys'])}
    FEM=table(VECTOR/'operators.npz');ROWS=cread(VECTOR/'conditional.csv')
    B=float(state['carrier_um_inv']); lead=float(state['lead_um'])
    actual=check_incident(state,dim,files)
    items=[];vectors=[];comp=[];qs=[];records=[]
    for pos,level in enumerate(state['levels']):
        level=str(level)
        f_ref={tag:modes_at(level,tag,files) for tag in ('Z1778','Z2177')}
        for n,row in enumerate(sections):
            if quality['mode']=='targets' and row['priority_pair']!='True':continue
            tag=row['board'];event=int(row['event']);s=int(row['source']);v=int(row['receiver'])
            assert tag==green['tags'][n] and event==green['event'][n]
            assert row['compatible']=='True'
            if row['prefix_key'] not in idin or row['suffix_key'] not in idout:raise ValueError(row)
            ip=idin[row['prefix_key']];isuf=idout[row['suffix_key']]
            f=state['incident'][ip,pos]
            M=state['post_transfer'][isuf,pos]
            L=float(row['length_um']);dx=float(row['dx_um']);dy=float(row['dy_um'])
            distance_mm=float(row['path_length_mm'])
            assert abs(distance_mm-float(row['source_entry_mm'])-L*.001-float(row['receiver_suffix_mm']))<1e-8
            phase=np.exp(1j*state['beta_envelope_um_inv'][pos]*L)
            attenuation=10**(-.005*distance_mm/20.)
            optical_phase=np.exp(1j*B*(1000.*distance_mm+2*lead))
            T=green['transfer_without_i'][n]
            predicted=f*phase
            local=1j*T@predicted
            exit_raw=M@local
            signal=exit_raw*attenuation*optical_phase
            assert mag(exit_raw)<=mag(local)*(1.+1e-7)
            assert mag(local)<=mag(f)*(1.+1e-7)
            rxvector=1j*M@T@np.diag(predicted)*attenuation*optical_phase
            assert np.max(abs(rxvector.sum(axis=-1)-signal))<1e-15
            rx0=rxvector[:,0];rxX=rxvector[:,1];rxY=rxvector[:,2]
            pA=mag(rx0+rxX)+mag(rxY);pB=2*abs(np.vdot(rx0+rxX,rxY))
            assert pA-pB<=mag(signal)+1e-18<=pA+pB+2e-18
            local0=mag(local[:1])
            assumed=mag(f)*float(cv[n]['p0'])
            noodd=mag(M[:,0])*assumed*attenuation**2
            altpower=None;altlocal=None;err=None
            if actual is not None:
                U,E,w=actual
                end=U@(np.exp(1j*L*w[pos])*E[ip,pos])
                err=np.linalg.norm(end-predicted)
                altlocal=1j*T@end;altpower=mag(M@altlocal)*attenuation**2
            ref=f_ref.get(tag,{}).get((s,v,round(float(row['source_entry_mm']),6)))
            if ref is not None:
                prior=np.array(json.loads(ref['exit']))@np.array([1.,1j])
                comp.append(dict(board=tag,event=event,source=s,receiver=v,level=level,
                    pre_odd_error=abs(mag(f[1:])/mag(f)-float(ref['pre_odd_share'])),
                    abs_rx_field_error=float(np.linalg.norm(prior-exit_raw)),
                    db_error=abs(db(mag(signal))-float(ref['path_db'])),
                    abs_power_error=abs(mag(signal)-float(ref['path_power']))))
            base={k:row[k] for k in ('board','event','source','receiver','priority_pair','source_entry_mm','receiver_entry_mm',
                                      'receiver_suffix_mm','length_um','gap_um','dx_um','dy_um','path_length_mm')}
            item=dict(**base,level=level,pre_idx=ip,post_idx=isuf,
                pre_guided=mag(f),pre_odd_frac=mag(f[1:])/mag(f),pre_X=abs(f[1])**2,pre_Y=abs(f[2])**2,
                local_guided=mag(local),local_db=db(mag(local)),local_fund=local0,local_alt_db=db(mag(altlocal)) if altlocal is not None else None,
                scalar_window_residual=err,rx_alt_db=_d(altpower) if altpower is not None else None,
                receiver_factor=mag(exit_raw)/mag(local),rx_guided=mag(signal),rx_guided_db=db(mag(signal)),
                rx_fund=mag(signal[:1]),rx_fund_db=db(mag(signal[:1])),
                rx_from_incident_odd_db=db(mag(rxX+rxY)),rx_from_reset_fund_db=db(noodd),
                rx_mixed_minus_reset_db=db(mag(signal)/noodd),
                rx_phaseY_min_db=db(max(0,pA-pB)),rx_phaseY_max_db=db(pA+pB),
                enter=cp(f),coupled=cp(local),rx_abs_phase=cp(signal),native_absolute=False)
            items.append(item)
            vectors.append(signal);records.append(rxvector)
            if alt is None:
                for v3 in ROWS:
                    if max(abs(float(v3[k])-value) for k,value in [('dx_um',dx),('dy_um',dy),('length_um',L)])>1e-6:continue
                    label=v3['case']
                    c=FEM[label+'_T'];c_alt=FEM[label+'_Talt']
                    odd=np.kron(np.eye(2),f[1:,None])
                    receiver=np.kron(np.eye(2),M[:,1:])
                    u=c@odd;r=receiver@u*attenuation
                    vct={**base,'level':level,'case':label,'grid_um':v3['h_um'],'pad_um':v3['pad_um'],
                           'omits_fundamental':True,'local_projection':'archived_FemSIM_odd_transfer_with_scalar_history'}
                    for lbl,arr in [('local',u),('after',r),('alt',receiver@c_alt@odd*attenuation)]:
                        vct.update({lbl+'_'+k:val for k,val in fem_ranges(arr).items()})
                    vct['x_to_y_difference_db']=vct['after_x_db']-vct['after_y_db']
                    if level=='h28w' and tag==v3['board'] and s==int(v3['source']) and v==int(v3['victim']):
                        vct['replay_max_error_db']=abs(vct['after_max_db']-float(v3['after_max_db']))
                        assert vct['replay_max_error_db']<1e-5
                    qs.append(vct)
    if dim==28:
        assert len(comp)==796
        assert max(r['abs_rx_field_error'] for r in comp)<1e-9
        assert sum('replay_max_error_db' in v for v in qs)==10
    cwrite('events.csv',items);cwrite('hybrid_polarization.csv',qs)
    if comp:cwrite('legacy_comparison.csv',comp)
    np.savez_compressed('port_components.npz',field=np.asarray(vectors),source_mode_terms=np.asarray(records),
       board=np.array([r['board'] for r in items]),event=np.array([int(r['event']) for r in items]),
       level=np.array([r['level'] for r in items]))
    cwrite('sources.csv',manifest(files))
    jwrite('event_checks.json',dict(dim=dim,event_rows=len(items),hybrid_pol_rows=len(qs),compared_to_archive=len(comp),
       max_abs_rx_field_error=max((r['abs_rx_field_error'] for r in comp),default=None),
       max_db_error=max((r['db_error'] for r in comp),default=None),
       max_power_error=max((r['abs_power_error'] for r in comp),default=None),
       max_straight_modal_residual=max((float(r['scalar_window_residual']) for r in items if r['scalar_window_residual'] is not None),default=None),
       all_analogous_legacy_verified=bool(comp),absolute_power=False))
    return items,np.asarray(vectors)

def aggregate(items,vectors,dim):
    indexed=defaultdict(lambda:defaultdict(list));lines=[];summary=[];rx=[]
    for k,r in enumerate(items):
        indexed[r['board'],r['level']][int(r['source'])-1,int(r['receiver'])-1].append(k)
    for (tag,level),pairs in indexed.items():
        cache={};stats=defaultdict(list)
        for (a,b),cols in pairs.items():
            waves=vectors[cols]
            y=np.sum(waves,axis=0)
            assert a!=b and mag(y)>0
            weights=np.sum(abs(waves)**2,axis=1)
            p=mag(y);pin=float(np.sum(weights));phase_stress=float(np.sum(np.sqrt(weights))**2)
            assert p<=phase_stress*(1+1e-12)
            p0=mag(y[:1]);cache[a,b]=(p,p0,pin,phase_stress)
            stats[b].append((a,y,p,p0,pin,phase_stress))
            lines.append(dict(board=tag,source=a+1,receiver=b+1,level=level,events=len(cols),
                  guided_power=p,guided_db=db(p),fund_power=p0,fund_db=db(p0),
                  incoherent_sections_db=db(pin),unknown_section_phase_stress_db=db(phase_stress),
                  coherent_minus_incoherent_db=db(p/pin),rx_vector=cp(y)))
        if level=='h28w':
            mats=np.full((4,N,N),np.nan)
            for (a,b),v in cache.items():mats[:,a,b]=v
            mask=np.isfinite(mats[0]);assert int(mask.sum())==len(pairs)
            assert np.all(np.isfinite(mats)==mask)
            np.savez_compressed(tag+'_partial.npz',route_ids=np.arange(1,N+1),partial_mask=mask,
                   co_guided_complex_sum_power=mats[0],co_fund_complex_sum_power=mats[1],
                   co_incoherent_sections_power=mats[2],co_unknown_section_phase_stress=mats[3])
            del mats
        channels=[]
        for b,events in stats.items():
            ind,y,P,P0,Pin,Pstress=zip(*events)
            y=np.array(y);P=np.array(P);P0=np.array(P0)
            el=mag(y.sum(axis=0));upper=np.sum(np.sqrt(Pstress))**2
            assert el<=upper*(1+1e-12)
            pk=int(np.argmax(P));s=float(P.sum())
            key=dict(board=tag,level=level,receiver=b+1,partial_sources=len(ind),
               missing_sources=1023-len(ind),strongest=int(ind[pk])+1,strongest_share=P[pk]/s,
               incoherent_inputs=s,incoherent_inputs_db=db(s),incoherent_fund_db=db(P0.sum()),
               common_phase_inputs_db=db(el),aligned_section_and_input_magnitudes_db=db(upper),
               incoherent_sections_and_inputs_db=db(sum(Pin)))
            rx.append(key);channels.append(key)
        u=max(cache,key=lambda xy:cache[xy][0])
        w=max(cache,key=lambda xy:cache[xy][1])
        q=max(channels,key=lambda p:p['incoherent_inputs'])
        yp=[r['incoherent_inputs'] for r in channels]
        summary.append(dict(board=tag,level=level,eligible_pairs=len(cache),rx_count=len(stats),
            total_shared_sites=sum(len(z) for z in pairs.values()),directed_multi_site=sum(len(z)>1 for z in pairs.values()),
            source=u[0]+1,receiver=u[1]+1,pair_max_db=db(cache[u][0]),fund_source=w[0]+1,fund_receiver=w[1]+1,
            fund_pair_max_db=db(cache[w][1]),victim=q['receiver'],strongest_at_victim=q['strongest'],
            partial_max_inbound_db=q['incoherent_inputs_db'],partial_inbound_mean_db=db(np.mean(yp)),
            partial_p95_inbound_db=db(np.quantile(yp,.95)),partial_p99_inbound_db=db(np.quantile(yp,.99)),
            equal_phase_assumption_max_db=max(r['common_phase_inputs_db'] for r in channels),
            unknown_phase_stress_max_db=max(r['aligned_section_and_input_magnitudes_db'] for r in channels),
            co_phenomenon_only=True,full_board_verified=False))
    cwrite('pairs.csv',lines);cwrite('receivers.csv',rx);cwrite('summary.csv',summary)
if __name__=='__main__':
    dim=int(sys.argv[1]);folder=sys.argv[2]
    data,fields=compile_events(dim,folder)
    aggregate(data,fields,dim)
