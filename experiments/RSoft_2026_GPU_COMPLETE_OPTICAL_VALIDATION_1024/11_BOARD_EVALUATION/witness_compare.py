"""Convergence, two-zone phase sensitivity and complex replay of O2 329→185 and 406→201."""
from board_base import *
import numpy as np
from numpy.linalg import norm
from itertools import product
from collections import defaultdict
def pow2(a): return np.sum(abs(a)**2,axis=-1)
def pair(src,rows,metrics,contrasts,signals,files,items,replay):
    geom=JOB/'witness_geometry'
    r=jread(geom/f'pair{src}.json')
    paths=[geom/f'pair{src}.json',geom/f'profile{src}.csv',geom/'geometry.csv']
    files.extend(paths)
    path=cread(paths[1])
    S,X,Y,T,A=np.array([[float(p[k])for p in path]for k in ['source_s_um','dx_um','dy_um','receiver_s_um','angle_deg']])
    cross=np.flatnonzero(np.diff(np.signbit(X)));assert len(cross)==2
    ids=cross;nodes=S[ids]-X[ids]*(S[ids+1]-S[ids])/(X[ids+1]-X[ids])
    dot=np.interp(nodes,S,A);gaps=np.hypot(X,Y)
    center=.5*(nodes[1]+nodes[0])
    assert nodes[0]>r['s0_um'] and nodes[-1]<r['s1_um']
    base=dict(board='O2',source=src,receiver=r['receiver'])
    raw={};impact={};scope={};profiles={}
    for N in (24,28,32):
        d=JOB/f'withist{src}_{N}'
        assert jread(d/'task.json')['state']=='COMPLETED'
        files.extend([d/'task.json',d/'predictions.csv',d/'histories.npz'])
        table=cread(d/'predictions.csv');assert len(table)==192
        with np.load(d/'histories.npz',allow_pickle=False)as f:
            z={k:f[k]for k in f.files}
        assert all(np.isfinite(v).all() for v in z.values())
        for row in table:
            key=row['key'];k=(N,row['mesh'],row['core'],int(float(row['taper_limit_um'])),row['history'],row['families'])
            assert k not in raw
            rows.append(row);raw[k]=row
            for role,tag in [('section','section_db'),('readout','conditional_port_db')]:
                v=z[key+'_'+role];value=float(row[tag]);delta=abs(db(pow2(v))-value)
                assert np.isfinite(value)and delta<1.e-10
                replay.append(delta);impact[k,role]=v
        for core in ('source','receiver'):
            d0=JOB/f'witop{src}_U'
            files.extend([d0/'operators.npz',d0/'operator_tests.csv',d0/'task.json'])
            name='U_'+core+'_220_evolving_all'
            with np.load(d0/'operators.npz',allow_pickle=False) as data:
                inc=data[core+'_220_increments'];s=data[core+'_source_um'];t=data[core+'_receiver_um']
            k=np.searchsorted(z['source_s_um'],s);j=np.searchsorted(z['receiver_t_um'],t)
            assert np.array_equal(z['source_s_um'][k],s)and np.array_equal(z['receiver_t_um'][j],t)
            v=np.einsum('kij,kj->ki',inc,z['launch_demodulated'][k])
            section=np.cumsum(v,axis=0)
            pre=z['launch_raw'][k]
            assert norm(section-z[name+'_profile'])<1.e-11
            att=10.**(-.005*float(raw[N,'U',core,220,'evolving','all']['path_mm'])/20.)
            u=np.einsum('kij,kj->ki',z['readout_demodulated'][j],v)*att
            readout=np.cumsum(u,axis=0)
            err=norm(readout[-1]-z[name+'_readout'])/norm(z[name+'_readout'])
            assert err<1.e-9 and abs(db(pow2(section[-1]))-db(pow2(z[name+'_section'])))<1.e-9
            prefix=f'h{N}w_{core}_'
            for label,data in [('source_um',s),('receiver_um',t),('section',section),('readout',readout),('launch',pre),
                               ('gap_um',np.interp(s,S,gaps)),('angle_deg',np.interp(s,S,A))]:
                profiles[prefix+label]=data
            for role,trace in [('section',section),('readout',readout)]:
                peak=int(np.argmax(pow2(trace)))
                for shift in (-400.,0.,400.):
                    division=center+shift
                    assert nodes[0]+100.<division<nodes[1]-100.
                    ix=np.searchsorted(s,division)
                    left=trace[ix-1];right=trace[-1]-left
                    incoh=pow2(left)+pow2(right)
                    rel=2.*np.vdot(left,right)
                    high=incoh+abs(rel);low=max(0.,incoh-abs(rel))
                    vout=pow2(trace[-1])
                    assert abs(vout-(incoh+rel.real))<1.e-10*incoh
                    signals.append(dict(**base,model=f'h{N}w',core=core,observable=role,
                        first_um=nodes[0],second_um=nodes[1],first_angle_deg=dot[0],second_angle_deg=dot[1],
                        division_um=division,division_offset_um=shift,division_gap_um=np.interp(division,S,gaps),
                        first_zone_db=db(pow2(left)),second_zone_db=db(pow2(right)),final_db=db(vout),
                        cumulative_peak_db=db(pow2(trace[peak])),cumulative_peak_station_um=s[peak],
                        incoherent_zones_db=db(incoh),coherent_minus_incoherent_db=db(vout/incoh),cross_phase_deg=np.angle(rel,deg=True),
                        relative_phase_min_db=db(low),relative_phase_max_db=db(high),normalized_overlap=abs(rel)/2./np.sqrt(pow2(left)*pow2(right)),
                        check_rel=err,absolute_valid=False,phase_reference='zone phases tied to one source, arbitrary partition sensitivity only'))
        for core,role in product(('receiver','source'),('section','readout')):
            ref=(N,'U',core,220,'evolving','all');a=impact[ref,role]
            def delta(k):
                b=impact[k,role]
                return db(pow2(b)/pow2(a))
            changed={'C':(N,'C',core,220,'evolving','all'),'M':(N,'M',core,220,'evolving','all'),
                'F':(N,'F',core,220,'evolving','all'),'window140':(N,'U',core,140,'evolving','all'),
                'window180':(N,'U',core,180,'evolving','all'),'frozen':(N,'U',core,220,'frozen','all'),
                'reset':(N,'U',core,220,'evolving','reset'),'same':(N,'U',core,220,'evolving','same'),
                'odd':(N,'U',core,220,'evolving','odd'),'other_core':(N,'U','source' if core=='receiver' else 'receiver',220,'evolving','all')}
            dlt={k:delta(v)for k,v in changed.items()}
            entry=dict(**base,model=f'h{N}w',core=core,observable=role,reference_db=db(pow2(a)),
                pre_odd_fraction=raw[ref]['input_odd_fraction'],**{k+'_minus_reference_db':v for k,v in dlt.items()})
            scope[ref,role]=entry
    assert len(raw)==576
    for (ref,role),e in scope.items():
        N,mesh,core,edge,history,families=ref
        a=impact[ref,role]
        row={**e}
        for n in [24,28,32]:
            b=impact[(n,mesh,core,edge,history,families),role]
            row[f'h{n}w_minus_reference_db']=db(pow2(b)/pow2(a))
        row['U_minus_F_db']=-row['F_minus_reference_db']
        row['F_minus_M_db']=row['F_minus_reference_db']-row['M_minus_reference_db']
        row['h32w_minus_h28w_db']=row['h32w_minus_reference_db']-row['h28w_minus_reference_db']
        row['discretization_max_abs_db']=max(abs(row[k])for k in ('U_minus_F_db','F_minus_M_db','h32w_minus_h28w_db','window180_minus_reference_db'))
        row['discretization_1db_pass']=row['discretization_max_abs_db']<=1.
        row['core_1db_pass']=abs(row['other_core_minus_reference_db'])<=1.
        row['conditional_status']='PARTIALLY_VALIDATED' if row['discretization_1db_pass']and row['core_1db_pass']else 'UNCONVERGED'
        row['observed_noise_verified']=False;row['absolute_status']='UNRESOLVED';row['absolute_valid']=False
        metrics.append(row)
    for core,role in product(('receiver','source'),('section','readout')):
        for N in [24,28,32]:
            k=(N,'U',core,220,'evolving','all')
            a=impact[k,role]
            for changed in [('angular_mesh',(N,'F',core,220,'evolving','all')),('integration_core',(N,'U','receiver' if core=='source'else 'source',220,'evolving','all')),
                 ('taper',(N,'U',core,180,'evolving','all')),('basis',((28 if N!=28 else 32),'U',core,220,'evolving','all'))]:
                b=impact[changed[1],role]
                phase=np.vdot(a,b)
                rb=norm(a-b*np.exp(-1j*np.angle(phase)))/norm(a)
                contrasts.append(dict(**base,observable=role,core=core,model=f'h{N}w',factor=changed[0],contrast_model=f'h{changed[1][0]}w',
                    reference_key=raw[k]['key'],contrast_key=raw[changed[1]]['key'],contrast_minus_reference_db=db(pow2(b)/pow2(a)),
                    phase_inner_deg=np.angle(phase,deg=True),normalized_mode_overlap=abs(phase)/norm(a)/norm(b),
                    phase_aligned_difference_rel=rb,absolute_valid=False))
    name=f'O2_{src}_coherent.npz';np.savez_compressed(name,**profiles)
    items.append(dict(section='mode_conversion',kind='oblique_two_contact_profiles',name=name,board='O2',
        units='complex amplitudes and station um',scope=f"{src} to {r['receiver']} local and conditional isolated tail",
        tier='modeled_mixed_history',status='UNCONVERGED',notes='Local partial sums in rotating basis. Absolute output unverified.'))
def main():
    files=[Path(__file__),HERE/'board_base.py',HERE/'witness_angular_history.py',HERE/'witness_pair.py',HERE/'angular_operator.py']
    items=[];rows=[];metrics=[];contrasts=[];signals=[];replay=[]
    for src in (329,406): pair(src,rows,metrics,contrasts,signals,files,items,replay)
    assert len(metrics)==24 and len(rows)==1152 and len(signals)==72
    reduced=[r for r in metrics if r['model']=='h28w']
    for name,table in [('families',rows),('sensitivity',metrics),('selected',reduced),('complex_effects',contrasts),('zone_phases',signals)]:
        cwrite(name+'.csv',table)
        items.append(dict(section='real_structure',kind='oblique_two_contact_'+name,name=name+'.csv',board='O2',
            units='dB, um, deg, normalized fraction',scope='329 to 185 and 406 to 201 local windows, angular integral and isolated tails',
            tier='modeled_mixed_history',status='UNCONVERGED',notes='Partition into zones changes no coherent total. Separate mesh and model checks.'))
    cwrite('sources.csv',manifest(files));jwrite('catalog_items.json',items)
    jwrite('checks.json',dict(pairs=2,reference='U mesh, 220 um taper, evolving history, both mode families and interfamily terms',
        cases=len(rows),replayed=len(replay),worst_replay_db=max(replay),h28w_rows=len(reduced),
        h28w_mesh_core_pass=sum(int(r['conditional_status']=='PARTIALLY_VALIDATED') for r in reduced),
        omitted='radiation, reflection, vector history, paired-floor calibration, other neighbours',
        physical_port_established=False,phase_sensitivity='two zones separated at midpoint between two signed crossings with ±400 um shifts. Never independent emitters.'))
    for r in reduced: print(r['source'],r['core'],r['observable'],r['reference_db'],r['discretization_max_abs_db'],r['other_core_minus_reference_db'],r['conditional_status'])
if __name__=='__main__':main()
