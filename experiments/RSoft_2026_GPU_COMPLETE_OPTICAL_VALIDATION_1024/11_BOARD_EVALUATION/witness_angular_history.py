"""Finite-window scalar couplings on the very same reconstructed O2 neighbourhoods as paired BeamPROP."""
from board_base import *
from angular_operator import response,MODE,LEVELS,WINDOW,MASK
from angular_geometry import Curve
from witness_pair import GEO,getcoords,mapped,TARGETS,RANK
from history_xt import table
from angle_history import propagate
from states import Engine
import numpy as np
from numpy.linalg import norm
import time
def integrate(src,tier):
    paths=[Path(__file__),HERE/'board_base.py',HERE/'witness_pair.py',HERE/'angular_geometry.py',HERE/'angular_operator.py',
          HERE/'angular_basis.py',GEO/f'pair{src}.json',GEO/f'profile{src}.csv',MODE]
    r=jread(paths[-3]);modes=table(MODE);a,b=getcoords(r)
    i,j=r['sref_um'],r['tref_um']
    n,ng_slow,ng_fast,hslow,hfast,order=LEVELS[tier]
    # Both include a shallow crossing and continuous tangent changes. Use the finer longitudinal phase grid for both.
    ng=ng_slow if src==329 else ng_fast
    h=np.sqrt(hslow*hfast) if src==329 else hfast*2.
    bounds=np.array(r['knots_um'])+r['s0_um'];coords=mapped(a,b,bounds)
    arrays={};checks=[];traces=[];t0=time.perf_counter()
    for which,c,d,s0,t0_,knobs in [('receiver',a,b,i,j,coords[:,3]),('source',b,a,j,i,coords[:,2])]:
        values,mid,points,width=response(c,d,s0,t0_,which,knobs,modes,n,ng,h,order)
        if which=='receiver':s=a.nearest(b.at(mid)[0]);t=mid
        else:s=mid;t=b.nearest(a.at(mid)[0])
        assert min(np.diff(s))>0 and min(np.diff(t))>0
        arrays[which+'_source_um']=s;arrays[which+'_receiver_um']=t;arrays[which+'_panels']=width
        arrays[which+'_all_nodes']=points
        for edge in WINDOW:
            inc=1j*values['out',edge,'total'];raw=inc.sum(axis=0)
            opposite=1j*values['back',edge,'total'].sum(axis=0)
            scale=values['out',edge,'absolute'].sum(axis=0)
            assert norm(raw,2)<=norm(scale,2)*(1.+1.e-10)
            tag=which+'_'+str(int(edge))
            arrays[tag+'_increments']=inc;arrays[tag+'_local']=raw
            arrays[tag+'_opposite']=opposite;arrays[tag+'_magnitude']=scale
            checks.append(dict(board='O2',source=src,receiver=r['receiver'],tier=tier,core=which,taper_limit_um=edge,
                L_um=r['L'],panels=len(width),max_panel_um=max(width),quadrature_order=n,core_nodes_side=ng,multipole_order=order,
                peak_coupling_db=db(norm(raw,2)**2),pure_odd_max_db=db(norm(raw[1:,1:],2)**2),pure_fund_all_db=db(norm(raw[:,0])**2),
                reverse_operator_raw_db=db(norm(opposite,2)**2),phase_ignored_magnitude_db=db(norm(scale,2)**2),
                max_deviation_from_window_um=max(0.,r['s0_um']-s.min(),s.max()-r['s1_um'],r['rx_start_um']-t.min(),t.max()-r['rx_end_um']),
                absolute_valid=False))
        print(src,tier,which,len(mid),time.perf_counter()-t0,flush=True)
    cwrite('operator_tests.csv',checks);np.savez_compressed('operators.npz',**arrays)
    cwrite('sources.csv',manifest(paths))
    jwrite('checks.json',dict(source=src,tier=tier,reference='same central source planes as paired native run. Infinite cladding SEM overlap, two core integration choices.',
        finite_end='planes normal to the integration guide. Passive interval from exact ray intersection at both central source planes.',
        includes_radiation=False,physical_valid=False))
def histories(src,n):
    ref=GEO/f'pair{src}.json';r=jread(ref);D=table(MODE)
    files=[Path(__file__),HERE/'angle_history.py',HERE/'states.py',HERE/'history_xt.py',HERE/'angular_operator.py',ref,RANK,MODE]
    e=Engine(n);z=e.z;beta=D['beta']-z.B
    samples=[r['s0_um'],r['sref_um'],r['s1_um']];post=[r['rx_start_um'],r['tref_um'],r['rx_end_um']]
    groups={}
    for t in ('C','M','F','U'):
        path=JOB/f'witop{src}_{t}/operators.npz';files.append(path)
        with np.load(path)as data:
            for which in ('receiver','source'):
                s=data[which+'_source_um'];u=data[which+'_receiver_um']
                samples.extend(s);post.extend(u)
                groups[t,which]=(s,u,{edge:data[which+'_'+str(int(edge))+'_increments'] for edge in WINDOW})
    S=np.unique(samples);T=np.unique(post)
    f=propagate(e,r['a'],S,'source');g=propagate(e,r['b'],T,'out')
    a0=np.searchsorted(S,r['sref_um']);b0=np.searchsorted(T,r['tref_um'])
    if n==28:
        with np.load(RANK)as q:
            idx=np.flatnonzero((q['source']==src)&(q['receiver']==r['receiver'])).item()
            rev=int(q['reverse_index0'][idx])
            assert max(norm(f[a0]-q['launch'][idx]),norm(g[b0]-q['own_tail'][rev]))<1.e-8
    amp=f*np.exp(-1j*(S[:,None]-r['sref_um'])*beta[None,:])
    tail=g*np.exp(1j*(T[:,None,None]-r['tref_um'])*beta[None,None,:])
    local_phase=np.exp(1j*(r['rx_end_um']-r['tref_um'])*beta)
    dist=(r['sref_um']+r['b']['stats']['length_mm']*1000.-r['tref_um'])*.001
    att=10.**(-.005*dist/20.)
    output=dict(source_s_um=S,receiver_t_um=T,launch_raw=f,readout_raw=g,launch_demodulated=amp,readout_demodulated=tail,
       entrance_amplitudes=f[np.searchsorted(S,r['s0_um'])],readout_after_region=g[np.searchsorted(T,r['rx_end_um'])])
    rows=[]
    for (mesh,which),(s,t,variants)in groups.items():
        A=np.searchsorted(S,s);B=np.searchsorted(T,t)
        assert np.array_equal(S[A],s)and np.array_equal(T[B],t)
        for edge,inc in variants.items():
            for history in ('evolving','frozen'):
                launch=amp[A]if history=='evolving'else np.broadcast_to(f[a0],(len(s),3))
                R=tail[B]if history=='evolving'else np.broadcast_to(g[b0],(len(s),3,3))
                for families,op in [('all',inc),('same',inc*MASK),('odd',inc*MASK*np.array([0.,1.,1.])),
                                    ('reset',inc)]:
                    if families=='reset':
                        base=launch[:,0]
                        assert min(abs(base))>.1
                        u=np.column_stack([norm(launch,axis=1)*base/abs(base),np.zeros((len(s),2))])
                    else:u=launch
                    v=np.einsum('kij,kj->ki',op,u)
                    h=np.einsum('kij,kj->ki',R,v)
                    w=(v.sum(axis=0)*local_phase)
                    y=h.sum(axis=0)*att
                    key=f'{mesh}_{which}_{int(edge)}_{history}_{families}'
                    output[key+'_section']=w;output[key+'_readout']=y
                    if mesh=='U' and edge==220 and history=='evolving' and families=='all':
                        output[key+'_profile']=np.cumsum(v,axis=0)
                        output[key+'_source_um']=s;output[key+'_receiver_um']=t
                    rows.append(dict(board='O2',source=src,receiver=r['receiver'],model=f'h{n}w',mesh=mesh,core=which,history=history,
                          families=families,taper_limit_um=edge,source_s_um=r['s0_um'],length_um=r['L'],key=key,
                          input_odd_fraction=norm(output['entrance_amplitudes'][1:])**2/norm(output['entrance_amplitudes'])**2,
                          section_db=db(norm(w)**2),section_fund_db=db(abs(w[0])**2),section_oddX_db=db(abs(w[1])**2),
                          section_oddY_db=db(abs(w[2])**2),path_mm=dist,conditional_port_db=db(norm(y)**2),
                          conditional_fund_db=db(abs(y[0])**2),absolute_valid=False))
    cwrite('predictions.csv',rows);np.savez_compressed('histories.npz',**output)
    cwrite('operators.csv',e.log.values());cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(source=src,model=f'h{n}w',profiles=len(samples),directed='nominal forward interaction in one local window only',
          endpoint='receiver continuation via isolated scalar model only',normalization='unit fundamental incident at source. Propagation surcharge included only in port column',
          limitations='isolated modes in overlap, sampled histories, no source radiation in coupling, no vector bend, no background control',absolute_valid=False))
if __name__=='__main__':
    if sys.argv[1]=='op':integrate(int(sys.argv[2]),sys.argv[3])
    if sys.argv[1]=='history':histories(int(sys.argv[2]),int(sys.argv[3]))
