"""Project actual vector supermodes over measured lengths. Keep the two ends distinct."""
from board_base import *
import numpy as np
import re
from fem_power import fields,mix,K
from fem_incident import gauges,polar,normalized,localized
from postbeam import BASIS,BFILES
from history_xt import mag,fem_ranges,table
from numpy.linalg import eigh,norm,svd
from collections import defaultdict
EXT=NEW/'04_INTERLAYER_COUPLING/fem'
NATIVE=OLDXT/'modal/femsim/axial_flux.csv'
SECT=JOB/'sections'
D=np.diag([1.,-1.,-1.,1.])

def read_case(code):
    legacy=code.startswith('axial_')
    if legacy:
        r,=[x for x in cread(NATIVE) if x['case']==code and x['group']=='higher']
        d=RAWOLD/r['raw']
    elif code.startswith('oh_'):
        d=JOB/code
    else:
        d=EXT/code
    f=d/('execution.json' if legacy else 'task.json')
    log=jread(f)
    assert log['rc']==0
    assert (log['success'] if legacy else log['state']=='COMPLETED')
    deck=d/'design.ind'
    if legacy:
        assert sha(deck)==log['design_sha256']
    else:
        check={**log['inputs'],**log['outputs']}
        assert check['design.ind']==sha(deck)
    src=deck.read_text()
    vals=defaultdict(list)
    for key,value in re.findall(r'^\s*([a-z0-9_.]+)\s*=\s*(\S+)',src,re.M):
        try: vals[key].append(float(value))
        except ValueError: vals[key].append(value)
    for k,v in dict(sim_tool='ST_FEMSIM',free_space_wavelength=1.31,dimension=3,delta=.0065,width=7,height=7,
                    background_index=1.5,fem_float=0,vector=2,neff_tol=1e-11,fem_nev=12,fem_nev_output=12).items():
        assert vals[k]==[v],(k,vals[k])
    for k in ('x','y'):
        assert len(vals['begin.'+k])==2 and vals['begin.'+k]==vals['end.'+k] and sum(vals['begin.'+k])==0.
    dx,dy=[2*vals['begin.'+k][1] for k in ('x','y')]
    grid=vals['grid_size'][0];pad=vals['boundary_max'][0]-.5*abs(dx)
    assert vals['grid_size_y'][0]==grid and abs(vals['boundary_max_y'][0]-.5*abs(dy)-pad)<1.e-7
    if code.startswith('oh_'):
        info=jread(d/'meta.json')
        assert info['design_sha256']==sha(deck) and abs(info['dx_um']-dx)+abs(info['dy_um']-dy)<1.e-7
    names=['out.nef']+[f'out_{q}.m{i:02d}' for i in range(12) for q in ('ex','ey','ez','hx','hy','hz','sz')]
    paths=[deck,f]+[d/n for n in names]
    assert all(sha(d/n)==log['outputs'][n] for n in names)
    ne=np.loadtxt(d/'out.nef')
    assert ne.shape==(12,3) and np.array_equal(ne[:,0],np.arange(12)) and np.max(abs(ne[:,2]))<1e-9
    assert np.all(ne[:4,1]>1.502) and np.all((ne[4:,1]>1.5)&(ne[4:,1]<1.502))
    decimals=max(len(row.split()[1].split('.')[1].rstrip('0')) for row in (d/'out.nef').read_text().splitlines() if row.strip())
    # A finer display can still be compared conservatively against the archive.
    assert decimals>=9,decimals
    meta=dict(case=code,source_version='V3_native_archive' if legacy else '2026_native_run',
       d=source_name(d),design_sha256=sha(deck),nef_sha256=sha(d/'out.nef'),record_sha256=sha(f),
       grid_um=grid,pad_um=pad,native_dx_um=dx,native_dy_um=dy,neff_decimal_places=decimals)
    return d,ne[:,1],meta,paths

def basis(d,n,dx,dy,ids,odd):
    """Signed Poynting metric and optimal localized sites in each vector family."""
    x,y,E,H,diag=fields(d,n,ids)
    ne=n[ids]
    count=len(ids);mid=count//2
    a=E.reshape(count,-1);b=H.reshape(count,-1)
    def metric(w):
        h=(E*w).reshape(count,-1)@b.T
        return (h+h.T)/2.
    G=metric(1.);g,N=eigh(G);T=(N*g**-.5)@N.T
    assert np.max(abs(g-1))<.01
    w=dx*x[None,:]+dy*y[:,None]
    f,R=eigh(T@metric((w<-1e-8)+.5*(abs(w)<=1e-8))@T)
    assert max(f[mid-1],1.-f[mid])<.01
    P=R[:,mid:];Q=R[:,:mid]
    if odd:
        def lab(B,s):
            u=y[:,None]-s*.5*dy;v=x[None,:]-s*.5*dx
            J=np.array([normalized(p((u,v))).ravel() for p in gauges()])
            A=np.kron(np.eye(2),J)
            F=B.T@T@a
            op,sv=polar((F/norm(F,axis=1)[:,None])@A.T)
            assert .90<sv.min() and sv.max()<1.08
            return B@op,sv
        P,p=lab(P,-1.)
        Q,q=lab(Q,1.)
        diag['min_spatial_overlap']=min(p.min(),q.min())
    assert norm(P.T@Q)<1.e-10
    delta=K*(ne-ne.mean())
    def apply(L):
        phase=np.exp(1j*L*delta)
        A=Q.T@(phase[:,None]*P)
        alt=Q.T@G@T@(phase[:,None]*(T@P))
        assert norm(P.T@(phase[:,None]*Q)-A.T)<1.e-10
        return A,alt
    a0,c0=apply(5750.)
    mt=mix(ne,x,y,E,H,dx,dy,5750.)
    assert np.max(abs(svd(a0,compute_uv=False)-mt['sv_amplitude']))<1e-11
    if odd and mt['status']=='section_conditional':
        comp,alt,_=localized(d,dict(dx_um=dx,dy_um=dy),5750.)
        assert max(norm(a0-comp),norm(c0-alt))<1.e-10
    diag.update(gram_defect=max(abs(g-1)),site_floor=max(f[mid-1],1.-f[mid]),Nx=len(x),Ny=len(y),
           external_reference_check='V3 fem_power.mix at 5750 um',sv_kappa_um_inv=svd(Q.T@(delta[:,None]*P),compute_uv=False))
    return apply,diag,dict(P=P,Q=Q,delta=delta,G=G,T=T,neff=ne)

def contexts(counter):
    out=[]
    if counter:
        g=table(JOB/'reverse/port_transfer.npz')
        src=cread(SECT/'outside_domain.csv')
        for r in src:
            if r['sense']!='counter':continue
            s=int(r['source']);v=int(r['receiver'])
            assert s+v==783 and r['board']=='O2'
            for lvl in ('h28w','s28w','h24w','s24w','h32w','s32w'):
                p,=[x for x in cread(JOB/'reverse/reverse_predictions.csv') if x['level']==lvl and x['source']==r['source']]
                out.append((r,lvl,g[f'{lvl}_{s}_through'][:,0],g[f'{lvl}_{v}_reverse'],
                            float(p['path_mm']),float(p['mixed_higher_only_to_input_guided_db'])))
    else:
        tt=table(JOB/'states28/states.npz')
        stats={(r['board'],r['event'],r['level']):r for r in cread(JOB/'transfer28/events.csv')}
        heads={k:i for i,k in enumerate(tt['prefix_keys'])}
        tails={k:i for i,k in enumerate(tt['suffix_keys'])}
        for r in cread(SECT/'events.csv'):
            for k,lvl in enumerate(tt['levels']):
                if lvl!='h28w':continue
                p=stats[r['board'],r['event'],lvl]
                out.append((r,lvl,tt['incident'][heads[r['prefix_key']],k],tt['post_transfer'][tails[r['suffix_key']],k],
                        float(r['path_length_mm']),float(p['rx_from_incident_odd_db']) if p['rx_from_incident_odd_db'] else None))
    return out

def main(codes):
    counter=all(x.startswith('oh_') for x in codes)
    assert counter or all(not x.startswith('oh_') for x in codes)
    data=contexts(counter)
    files=[Path(__file__),HERE/'history_xt.py',HERE/'board_base.py',SCRIPTS/'fem_power.py',SCRIPTS/'fem_incident.py',
       SCRIPTS/'postbeam.py',SECT/'events.csv',SECT/'outside_domain.csv',NATIVE,*[BASIS/x for x in BFILES[1:]]]
    if counter:files.extend([JOB/'reverse/port_transfer.npz',JOB/'reverse/reverse_predictions.csv'])
    else:files.extend([JOB/'states28/states.npz',JOB/'transfer28/events.csv'])
    rows=[];selfchecks=[];maps={};keycount=0;neff_table=[];families=[]
    for code in codes:
        d,n,meta,logs=read_case(code);files.extend(logs)
        dx,dy=meta['native_dx_um'],meta['native_dy_um']
        print(code,dx,dy,meta['grid_um'],meta['pad_um'],flush=True)
        for mid,ne in enumerate(n):neff_table.append(dict(case=code,mode=mid,family='fundamental' if mid<4 else 'odd',neff=ne))
        fund,diag0,af=basis(d,n,dx,dy,np.arange(4),False)
        odd,diag1,ao=basis(d,n,dx,dy,np.arange(4,12),True)
        for fam,v,z in [('fund',af,diag0),('odd',ao,diag1)]:
            for a,b in v.items():maps[f'{code}_{fam}_{a}']=b
            selfchecks.append({**meta,'family':fam,**z})
        count=0
        for r,lvl,f,suffix,path,scalar in data:
            x,y=float(r['dx_um']),float(r['dy_um'])
            # Reversing both transverse offsets exchanges the two sites.
            if abs(dx-x)+abs(dy-y)<1.e-7:method='direct'
            elif abs(dx+x)+abs(dy+y)<1.e-7:method='reciprocal'
            elif counter and abs(dx-x)+abs(dy+y)<1.e-7:method='reflected'
            else:continue
            L=float(r['length_um']);s=int(r['source']);v=int(r['receiver'])
            assert L>0 and mag(f)<=1.000001 and norm(suffix,2)<=1.000001
            A0,alt0=fund(L)
            A,alt=odd(L)
            if method=='reciprocal':A=A.T;alt=alt.T
            if method=='reflected':A=D@A.T@D;alt=D@alt.T@D
            # max |vector perturbation| due to rounding each printed n_eff only.
            rad=.5e-9*L*K
            baseline=dict(board=r['board'],event=r['event'],source=s,other=v,level=lvl,
                reference='IN_to_IN' if counter else 'IN_to_OUT',
                length_um=L,dx_um=x,dy_um=y,path_mm=path,orientation=method,**meta)
            for name,op,op2 in [('fund',A0,alt0),('odd',A,alt)]:
                sigma=svd(op,compute_uv=False);amp=sigma[0];margin=20*math.log10(amp/rad) if amp>0 else None
                families.append({**baseline,'family':name,'sv_amplitude':sigma,'sv_perturbation_norm':norm(op-op2,2),
                    'print_floor_db':db(rad**2),'print_margin_db':margin,'display_resolved':bool(amp>rad),
                    'best_section_db':db(amp**2) if amp>rad else None,
                    'above_display_by_10dB':bool(amp>=math.sqrt(10)*rad),'full_validation':False})
            inp=np.kron(np.eye(2),f[1:,None])
            receive=np.kron(np.eye(2),suffix[:,1:])*10**(-.005*path/20.)
            local=A@inp;rx=receive@local;rxalt=receive@alt@inp
            amp=norm(rx,ord=2);error=norm(receive,2)*rad*norm(inp,2)
            measurable=amp>error and amp>0
            metric=fem_ranges(rx)
            val={('rx_'+k):v if measurable else None for k,v in metric.items()}
            packed={('site_'+k):v if norm(local,2)>rad*norm(inp,2) else None for k,v in fem_ranges(local).items()}
            key=f'site{keycount:05d}'
            maps[key+'_C']=A;maps[key+'_incident']=f;maps[key+'_output']=rx;maps[key+'_suffix']=suffix
            keycount+=1
            rows.append({**baseline,'operator_key':key,'odd_fraction':mag(f[1:])/mag(f),'scalar_odd_only_db':scalar,
               'rx_print_floor_db':db(error**2),'rx_best_print_margin_db':20*math.log10(amp/error) if amp>0 and error>0 else None,
               'rx_best_print_resolved':bool(measurable),'rx_above_display_by_10dB':bool(amp>=math.sqrt(10)*error and error>0),
               **packed,**val,'rx_metric_variant_max_db':db(norm(rxalt,2)**2) if measurable else None,
               'rx_guided_fundamental_port_db':db(norm(rx[[0,3]],2)**2) if norm(rx[[0,3]],2)>error else None,
               'vector_minus_scalar_db':val['rx_max_db']-scalar if measurable and scalar is not None else None,
               'tier':'local_vector_modes_with_scalar_history','includes_fundamentals_in_section':False,
               'nominal_receiver_reached':not counter,'full_native_receiver_db':None,'absolute_valid':False})
            count+=1
        assert count>0,code
        print(code,'sites*levels',count,flush=True)
    cwrite('modes.csv',neff_table);cwrite('diagnostics.csv',selfchecks)
    cwrite('hybrid.csv',rows);cwrite('sections.csv',families)
    np.savez_compressed('operators.npz',**maps)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(conditional_events=len(rows),input_cases=len(codes),
        worst_poynting_relative_error=max(r['sz_relative_l2'] for r in selfchecks),
        worst_gram_defect=max(r['gram_defect'] for r in selfchecks),
        min_parity_overlap=min(r['min_spatial_overlap'] for r in selfchecks if r['family']=='odd'),
        endpoint_verified=False,includes_vector_bends=False,other_end='input' if counter else 'output',
        reference='launch at unit scalar fundamental then odd-mode block of full vector cross-section',
        phase_reference='single-site only, mean phase removed, max over arbitrary incoming polarization',
        print_floor='9 decimal n_eff display alone, excludes solver error and all physical backgrounds'))
if __name__=='__main__':main(sys.argv[1:])
