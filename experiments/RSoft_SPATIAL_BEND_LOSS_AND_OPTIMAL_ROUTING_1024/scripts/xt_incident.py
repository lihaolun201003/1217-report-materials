"""Conditional directional transfer on common co-propagating straight sections.

An isolated scalar launch runs continuously to the shared straight. A matched-
guide 3-mode local coupler acts only there. The conditional coupled amplitude
propagates down the actual remaining receiver by the independent scalar solver.
No conversion of a partial result to a whole-board power acceptance claim.
"""
from sem_check import Solver,CONFIGS,guard,encode
from modal_xt import WORK,db
from spatial import *
import argparse
MROOT=ROOT/'11_loss_aware_milp'
def load_routes(tag):
    p=BOARDS[tag] if tag in BOARDS else MROOT/tag/'routes_ramp.json'
    return routes(p)
def assemble(r):
    q=derive(r['parts'])
    parts=[i for i,t in enumerate(r['parts']) for _ in unpack(t)]
    assert len(parts)==len(q['sequence'])
    return {**q,'pieces':parts}
def target(a,j):
    for k,(p,t) in enumerate(zip(a['pieces'],a['analytic'])):
        if p==j and t['kind']=='line3':
            yield k,t,np.array(t['p']),np.array(t['t']),t['s1_mm']-t['s0_mm']
def match(a,b,r):
    tests=[]
    for ia,x,pa,ta,La in target(a,int(r['part_i'])):
        for ib,y,pb,tb,Lb in target(b,int(r['part_j'])):
            if np.linalg.norm(ta-tb)>1.e-8 or abs(ta[2])>1.e-10:continue
            offset=(pb-pa)@ta
            u=max(0.,offset);v=max(0.,-offset)
            l=min(La-u,Lb-v)
            if l<0 or abs(l-float(r['length_mm']))>1.e-7:continue
            P=pa+ta*u;Q=pb+tb*v
            d=(Q-P)*1000
            perp=unit(np.cross([0.,0.,1.],ta))
            dx=float(perp@d);dy=float(d[-1])
            if max(abs(abs(dx)-float(r['dx_um'])),abs(abs(dy)-float(r['dy_um'])))>1.e-4:continue
            align=max(np.linalg.norm(perp-x['frame_x']),np.linalg.norm(perp-y['frame_x']))
            tests.append(dict(dx_signed=dx,dy_signed=dy,frame_error=align,shared_mm=l,
                    piece_i=ia,piece_j=ib,si=x['s0_mm']+u,sj=y['s0_mm']+v))
    if len(tests)>1:
        # Coincident numerical endpoint records must define identical windows.
        assert all(abs(t['si']-tests[0]['si'])<1.e-8 and abs(t['sj']-tests[0]['sj'])<1.e-8 for t in tests)
    if not tests:raise ArithmeticError(r)
    return tests[0]
def cut(q,m,axis):
    k=m['piece_'+axis];start=m['s'+axis];L=m['shared_mm']
    seq=q['sequence'];t=q['analytic'][k]
    assert max(map(abs,seq[k][1:]))<1.e-12
    head=(start-t['s0_mm'])*1e3;tail=(t['s1_mm']-start-L)*1e3
    assert min(head,tail)>=-1.e-5
    before=seq[:k]+([[head,0.,0.]] if head>1.e-9 else [])
    after=([[tail,0.,0.]] if tail>1.e-9 else [])+seq[k+1:]
    assert abs(sum(v[0] for v in before)-start*1000.)<1.e-5
    assert abs(sum(v[0] for v in before+after)+L*1e3-1e3*q['stats']['length_mm'])<1.e-5
    return before,after
def prop(solver,state,sections):
    v=state
    for L,x,y in sections:v=solver.apply(L,x,y,v)[0]
    return v
def complex_list(a):
    return np.column_stack([a.real,a.imag]).tolist()
def dblog(x):return 10*math.log10(x) if x>0 else None

def conditional(row,m,launch,receive,axis,z):
    baxis='j' if axis=='i' else 'i'
    i=int(row[axis]);j=int(row[baxis]);L=1000*m['shared_mm']
    prefix,_=cut(launch,m,axis);_,suffix=cut(receive,m,baxis)
    edge=[[z.c.lead,0.,0.]]
    v=prop(z,z.start,edge+prefix)
    f=z.modes@v
    d=float(np.vdot(f,f).real);odd=float(np.vdot(f[1:],f[1:]).real)
    actual_end=z.modes@z.apply(L,0.,0.,v)[0]
    predicted_end=f*np.exp(1j*z.beta*L)
    # Phase-matched 0<->0 and the x,y odd block. Different propagation
    # constants preclude treating fundamental<->odd as phase-matched.
    sign=1. if m['dx_signed']*m['dy_signed']>=0 else -1.
    kx=float(row['kxx_um_inv']);ky=float(row['kyy_um_inv']);kxy=sign*float(row['kxy_um_inv'])
    K=np.array([[kx,kxy],[kxy,ky]])
    ev,V=np.linalg.eigh(K)
    trans=np.zeros((3,3));trans[0,0]=math.sin(float(row['k0_um_inv'])*L)
    trans[1:,1:]=(V*np.sin(ev*L))@V.T
    coupled=1j*trans@predicted_end
    p=float(np.vdot(coupled,coupled).real)
    assert p>0 and p<=float(row['p0'])*abs(f[0])**2+odd*float(row['pOdd'])+1e-14
    # Transfer model uses matched axes. Never apply it to unqualified twists.
    aligned=bool(m['frame_error']<1.e-7)
    end_mix=1j*trans@actual_end
    mixed_power=float(np.vdot(end_mix,end_mix).real)
    p_upper=float(row['p0'])*abs(f[0])**2+odd*float(row['pOdd'])
    info=dict(source=i,victim=j,entry_mm=m['s'+axis],receiver_entry_mm=m['s'+baxis],shared_mm=L*.001,
        gap_um=float(row['gap_um']),dx_um=m['dx_signed']*(1 if axis=='i' else -1),dy_um=m['dy_signed']*(1 if axis=='i' else -1),
        axis_mismatch=m['frame_error'],aligned=aligned,pre0=abs(f[0])**2,prex=abs(f[1])**2,prey=abs(f[2])**2,
        pre_window=float(np.vdot(v,v).real),pre_odd_share=odd/d,entrance_coefficients=complex_list(f),
        exit_isolated_projection=complex_list(actual_end),guided_block_end_residual=np.linalg.norm(actual_end-predicted_end),
        assumed_largest_axis_power=p_upper,assumed_largest_axis_db=dblog(p_upper))
    if not aligned:return info,None
    # Evaluate the linear receiver transfer at an isolated terminal amplitude.
    # Normalize first, which avoids underflow on a weak launch.
    rec=prop(z,z.modes.T@(coupled/math.sqrt(p)),suffix+edge)
    measured=(z.modes@rec)*math.sqrt(p)
    ll=m['s'+axis]+L*.001+sum(t[0]/1000 for t in suffix)
    receive_path=receive['stats']['length_mm']
    expected=m['s'+axis]+receive_path-m['s'+baxis]
    assert abs(ll-expected)<1.e-8
    power=float(np.vdot(measured,measured).real)
    assert 0<power<=p*(1+1.e-7)
    decay=10**(-ll*.005/10)
    p_rx=power*decay
    info.update(local_3_power=p,local_3_db=dblog(p),local_alt_projection_db=dblog(mixed_power),
        outgoing_db_before_alpha=dblog(power),path_length_mm=ll,receiver_factor=power/p,
        path_power=p_rx,path_db=dblog(p_rx),fund_power=abs(measured[0])**2*decay,
        pre_coupling_phase=complex_list(predicted_end),post_coupling=complex_list(coupled),
        exit=complex_list(measured),total_coupling_resolved=False)
    return info,p_rx

def do(tag,level):
    assert (WORK/(tag+'_sections.csv')).is_file()
    rows=cread(WORK/(tag+'_sections.csv'))
    records=load_routes(tag);geom={};events=[];deferred=0
    z=Solver(CONFIGS[level],save_min=1)
    accumulated=np.zeros((1024,1024));incoherent=np.zeros_like(accumulated)
    valid=np.zeros_like(accumulated,dtype=bool)
    missing=np.zeros_like(valid)
    for n,r in enumerate(rows):
        if n%10==0:guard()
        ids=[int(r[v]) for v in ('i','j')]
        for rid in ids:
            if rid not in geom:geom[rid]=assemble(records[rid-1])
        a,b=[geom[i] for i in ids];m=match(a,b,r)
        for axis,x,y in [('i',a,b),('j',b,a)]:
            q,p=conditional(r,m,x,y,axis,z)
            events.append(dict(board=tag,level=level,section=n,**q))
            i=q['source']-1;j=q['victim']-1
            if p is None:missing[i,j]=True;deferred+=1;continue
            accumulated[i,j]+=math.sqrt(p);incoherent[i,j]+=p;valid[i,j]=True
    assert len(rows)*2==len(events)
    valid&=~missing
    # Add field magnitudes across the same directed pair for a phase stress.
    # Independent transmitters then add in the linear POWER domain.
    high=np.where(valid,accumulated**2,np.nan)
    ref=np.where(valid,incoherent,np.nan)
    inbound=np.where(valid.any(axis=0),np.nansum(high,axis=0),np.nan)
    assert np.nanmax(high)<=np.nanmax(inbound)+1e-20 and not valid.diagonal().any()
    dest=WORK/'incident';dest.mkdir(parents=True,exist_ok=True)
    name=tag+'_'+level
    cwrite(dest/(name+'_events.csv'),events)
    np.savez_compressed(dest/(name+'_power.npz'),conditional_coherent_stress=high,partial_valid=valid,conditional_incoherent=ref,
        partial_inbound=inbound,unaligned=missing,route_ids=np.arange(1,1025))
    su,vic=np.unravel_index(np.nanargmax(high),high.shape)
    strongest=max((r for r in events if r['aligned']),key=lambda r:r['path_power'])
    result=dict(board=tag,level=level,n_sections=len(rows),directed=int(valid.sum()),axis_deferred=deferred,partial_victims=int(np.isfinite(inbound).sum()),
          assumed_compatible=True,max_partial_pair_db=dblog(float(np.nanmax(high))),source=int(su+1),victim=int(vic+1),
          max_partial_inbound_db=dblog(float(np.nanmax(inbound))),inbound_victim=int(np.nanargmax(inbound)+1),
          max_incoherent_pair_db=dblog(float(np.nanmax(ref))),max_straight_residual=max(a['guided_block_end_residual'] for a in events),
          peak_incident_odd=max(a['pre_odd_share'] for a in events),strongest_event_odd=strongest['pre_odd_share'],
          carrier_model=encode(z.c),absolute_board_valid=False)
    jwrite(dest/(name+'_summary.json'),result);print(result,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tags',nargs='*',default=['Z1778','Z2177'])
    p.add_argument('--level',default='s24w');p.add_argument('--match',action='store_true')
    args=p.parse_args()
    if args.match:
        for tag in args.tags:
            a=load_routes(tag);ev=cread(WORK/(tag+'_sections.csv'));hits=[]
            for r in ev:
                g,h=[assemble(a[int(r[j])-1]) for j in ['i','j']]
                hits.append(match(g,h,r))
            print(tag,len(hits),max(y['frame_error'] for y in hits),sum(y['frame_error']>1e-7 for y in hits))
    else:
        for tag in args.tags:do(tag,args.level)
        dest=WORK/'incident'
        cwrite(dest/'summary.csv',[jread(p) for p in sorted(dest.glob('*_summary.json'))])

