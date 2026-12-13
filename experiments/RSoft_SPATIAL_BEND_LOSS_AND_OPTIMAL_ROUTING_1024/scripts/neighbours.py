"""3-D pair screen, direction-dependent source lengths, conditional coupling.
Geometric brackets enclose true centreline distances. The conversion to power
is an engineering stress scenario and gives no certified Maxwell bound.
"""
from gaps import *
import gzip,io
KREF=cread(RF/'optical_database/interlayer_coupling.csv')
KREF=[v for v in KREF if v['spacing_um']]
KAP={float(v['spacing_um']):float(v['scalar_kappa_envelope_um_inv']) for v in KREF}
SCALAR={float(v['center_spacing_um']):float(v['scalar_kappa_um_inv']) for v in cread(V/'L_interlayer_proximity/parallel_coupling_v2.csv') if float(v['dx_um'])==0}
def db(x):
    return float(10*math.log10(x)) if x>0 else None
def logk(um):
    a=sorted(SCALAR)
    if um<min(a) or um>max(a):raise ValueError(um)
    return math.exp(np.interp(um,a,[math.log(SCALAR[d]) for d in a]))
def tang(a,p):
    if not a.center:return unit(np.subtract(a.q,a.p))
    n=unit(np.cross(np.subtract(a.p,a.center),np.subtract(a.q,a.center)))
    return unit(np.cross(n,np.subtract(p,a.center)))
def span_length(a):
    return a.radius*a.angle if a.center else math.dist(a.p,a.q)
def range_upper(x,y,R):
    """Every point at distance <=R projects inside both x and crosswise slabs."""
    u=ct.sub(x.q,x.p); v=ct.sub(y.q,y.p)
    lu=math.hypot(*u);lv=math.hypot(*v)
    if not lu or not lv:return span_length(x)
    ex=tuple(z/lu for z in u)
    w=ct.sub(y.p,x.p);a=ct.dot(w,ex);b=ct.dot(v,ex)
    h=R+x.sag()+y.sag()+GUARD
    lower=max(0.,a+min(0,b)-h)
    upper=min(lu,a+max(0,b)+h)
    # Intersect with the infinite-line normal tube of y.
    ey=tuple(z/lv for z in v)
    e=ct.add(ex,-ct.dot(ey,ex),ey)
    sn=math.hypot(*e)
    if sn>1.e-8:
        c=ct.dot(w,e)/sn
        lower=max(lower,(c-h)/sn)
        upper=min(upper,(c+h)/sn)
    # Projection coordinate along a circular chord has slope >= cos(angle/2).
    return min(span_length(x),max(0.,upper-lower)/math.cos(x.angle/2))
def parallel_section(x,y):
    if x.center or y.center:return 0.
    u=ct.sub(x.q,x.p);v=ct.sub(y.q,y.p)
    if math.hypot(*ct.cross(u,v))>1.e-9*math.hypot(*u)*math.hypot(*v):return 0.
    length=math.hypot(*u);ex=tuple(c/length for c in u)
    a,b=sorted(ct.dot(ct.sub(pt,x.p),ex) for pt in (y.p,y.q))
    return max(0,min(length,b)-max(0,a))
def evaluate(rr,tag,record_events=False):
    idx=board_idx(rr)
    arc=idx.parts; R=.1
    n=len(rr)
    best=np.full(n,np.inf);low=np.full(n,np.inf);who=np.zeros(n,dtype=int)
    routePieces=defaultdict(list)
    for v in arc:routePieces[v.tag[0]].append(v)
    near=np.zeros((n,n),bool); minD=np.full((n,n),np.nan);maxD=minD.copy()
    env=np.zeros((n,n),float); parallel=np.zeros_like(env)
    nEvt=np.zeros_like(env,dtype=int)
    lengths=np.array([sum(map(part_length,r['parts']))*1000 for r in rr])
    stats=Counter(); outdir=S/'pairs'/tag;outdir.mkdir(exist_ok=True,parents=True)
    t0=time.monotonic();top=[];special=[];mask=np.zeros_like(near)
    filename=outdir/'events.csv.gz'
    with gzip.open(filename,'wt',encoding='utf-8',newline='') as f:
        w=csv.writer(f)
        w.writerow(['i','j','part_i','part_j','kind_i','kind_j','lo_um','hi_um','overlap_mm','directed_angle_deg','x1','y1','z1','x2','y2','z2','source_i_extent_mm','source_j_extent_mm','amp_i','amp_j','scalar_parallel_amplitude'])
        for off in range(0,len(arc),256):
            box=idx.box[off:off+256]+[-R,-R,R,R]
            a,b=idx.tree.query(g.shapely.box(*box.T));a+=off
            keep=(idx.rid[a]<idx.rid[b]) & (np.maximum(idx.lo[a]-idx.hi[b],idx.lo[b]-idx.hi[a])<=200)
            for ix,jx in zip(a[keep].tolist(),b[keep].tolist()):
                x=arc[ix]; y=arc[jx]; stats['tested']+=1
                pair=bracket(x.arc,y.arc,R+GUARD,.000025)
                if pair is None:continue
                lo,hi,p,q=pair
                if lo>R+GUARD:continue
                assert hi>=.05-1e-7 and hi-lo<.00002501,(lo,hi)
                i=x.tag[0]-1; j=y.tag[0]-1
                stats['pieces_in_screen']+=1
                for u,v in [(i,j),(j,i)]:
                    low[u]=min(lo,low[u])
                    if hi<best[u]:best[u]=hi;who[u]=v+1
                    minD[u,v]=min(lo*1000,minD[u,v])
                    maxD[u,v]=min(hi*1000,maxD[u,v])
                    near[u,v]=True;nEvt[u,v]+=1
                par=parallel_section(x.arc,y.arc)
                ca,cb=tang(x.arc,p),tang(y.arc,q)
                deg=angle(ca,cb)
                if par>1.e-9:stats['parallel_piece_pairs']+=1
                ki,kj=rr[i]['parts'][x.tag[1]]['kind'],rr[j]['parts'][y.tag[1]]['kind']
                if abs(p[2]-q[2])<1.e-9 and ki==kj=='flat':stats['coplanar_near']+=1
                if math.dist(p[:2],q[:2])<1.e-7 and ki==kj=='flat' and min(deg,180-deg)>1.e-5:
                    stats['projected_transverse_contacts']+=1
                special_flag=ki not in ('flat','transition') or kj not in ('flat','transition')
                if special_flag:stats['spatial_pair_pieces']+=1
                # Stepwise hold the larger tabulated value on [50,75), [75,100).
                amps=[]
                for u,v,r,s in [(i,j,x.arc,y.arc),(j,i,y.arc,x.arc)]:
                    l100=range_upper(r,s,.1)
                    l75=range_upper(r,s,.075) if lo<.075 else 0.
                    amp=(max(0.,l100-l75)*KAP[75]+l75*KAP[50])*1000
                    if hi<=.10000001 and l100<1.e-13 and par>1.e-8:raise AssertionError((i,j,l100,par))
                    env[u,v]+=amp
                    amps.append((l100,amp))
                mpar=None
                if par>1.e-9 and hi<=.10000001 and min(deg,180-deg)<1.e-6:
                    sep=max(50.,min(100.,500*(hi+lo)))
                    mpar=logk(sep)*1000*par
                    if deg<1.e-6:
                        parallel[i,j]+=mpar;parallel[j,i]+=mpar
                        mask[i,j]=mask[j,i]=True;stats['codirectional_parallel']+=1
                    else:stats['counterdirectional_parallel']+=1
                w.writerow([i+1,j+1,x.tag[1],y.tag[1],ki,kj,lo*1000,hi*1000,par,deg,*p,*q,amps[0][0],amps[1][0],amps[0][1],amps[1][1],mpar])
                if par>.001 or special_flag or (hi<.052 and min(deg,180-deg)<.1):
                    row=dict(board=tag,route_a=i+1,route_b=j+1,part_a=x.tag[1],part_b=y.tag[1],kind_a=ki,kind_b=kj,
                        lower_um=lo*1000,upper_um=hi*1000,pt_a_mm=p,pt_b_mm=q,directed_angle_deg=deg,
                        exact_parallel_length_mm=par,stress_a_power_db=db(amps[0][1]**2),stress_b_power_db=db(amps[1][1]**2),
                        parallel_local_scenario_db=db(math.sin(mpar)**2) if mpar is not None else None)
                    if special_flag:special.append(row)
                    else:top.append(row)
            if off%4096==0:print(tag,off,stats['pieces_in_screen'],round(time.monotonic()-t0,1),flush=True)
    for r in np.where(best>R)[0]:
        row=nearest(idx,routePieces[r+1],.000025)
        low[r]=row['lower_um']/1000;best[r]=row['upper_um']/1000;who[r]=row['nearest_route']
    assert np.isfinite(best).all() and np.max(best-low)<.0000251 and min(who)>0
    # Every other pair receives ONLY the conditional >100 um tail. Never a measured zero.
    stress=(env+lengths[:,None]*KAP[100])**2
    np.fill_diagonal(stress,np.nan)
    ppar=np.full_like(stress,np.nan); ppar[mask]=np.sin(parallel[mask])**2
    native=np.full_like(stress,np.nan)
    cumulative=np.nansum(stress,axis=0)
    partial=np.where(mask.any(axis=0),np.nansum(ppar,axis=0),np.nan)
    assert np.isfinite(stress).sum()==n*(n-1)
    np.savez_compressed(X/f'{tag}_crosstalk.npz',native_power=native,native_valid=np.isfinite(native),
                  parallel_coprop_power=ppar,parallel_coprop_partial_mask=mask,
                  engineering_stress_power=stress,engineering_scenario_mask=np.isfinite(stress),near_100um=near,
                  gap_lo_um=minD,gap_hi_um=maxD,near_piece_counts=nEvt,route_ids=np.arange(1,n+1))
    cwrite(X/f'{tag}_nearest.csv',[dict(route_id=i+1,nearest_route=int(who[i]),lower_um=low[i]*1000,
        upper_um=best[i]*1000,near_routes=int(near[i].sum()),coprop_parallel_pairs=int(mask[i].sum()),
        partial_parallel_inbound_db=db(partial[i]),stress_inbound_db=db(cumulative[i]),worst_stress_source=int(np.nanargmax(stress[:,i]))+1) for i in range(n)])
    def sortkey(x):return x['stress_a_power_db'] if x['stress_a_power_db'] is not None else -1.e6
    cwrite(X/f'{tag}_spatial_neighbours.csv',sorted(special,key=sortkey,reverse=True))
    cwrite(X/f'{tag}_parallel_risks.csv',sorted(top,key=sortkey,reverse=True))
    worst=np.unravel_index(np.nanargmax(stress),stress.shape)
    closest=np.unravel_index(np.nanargmax(ppar),ppar.shape) if mask.any() else None
    summary=dict(board=tag,directed_pairs=n*(n-1),within_screen=int(near.sum()),direct_native_resolved=0,
        direct_native_worst_db=None,parallel_partial_pairs=int(mask.sum()),
        partial_peak_db=db(np.nanmax(ppar)) if mask.any() else None,partial_worst_pair_1based=[int(z+1) for z in closest] if closest else None,
        partial_peak_channel_db=db(np.nanmax(partial)) if mask.any() else None,
        stress_worst_directed_1based=[int(z+1) for z in worst],stress_worst_pair_db=db(np.nanmax(stress)),stress_max_inbound_db=db(cumulative.max()),
        stress_worst_victim=int(np.argmax(cumulative)+1),min_gap_upper_um=min(best)*1000,min_gap_lower_um=min(low)*1000,
        median_nearest_upper_um=np.median(best)*1000,max_bracket_width_um=max(best-low)*1000,
        max_parallel_length_mm=max(x['exact_parallel_length_mm'] for x in [*top,*special]),**stats)
    jwrite(X/f'{tag}_metrics.json',summary)
    print(summary,round(time.monotonic()-t0,2),flush=True)
    return summary
if __name__=='__main__':
    for tag in sys.argv[1:] or ['Z1778','Z2177']:
        f=BOARDS[tag] if tag in BOARDS else ROOT/'11_loss_aware_milp'/('robust32/R4' if tag=='R4' else tag)/'routes_ramp.json'
        evaluate(routes(f),tag)
    cwrite(ROOT/'crosstalk_coverage.csv',[jread(f) for f in sorted(X.glob('*_metrics.json'))])
