"""Sensitivity of the *existing* design-rule margins to position errors.
Use each screened piece pair once. Apply the nominal separation class under
deformation. Direction-dependent power is not inferred from a distance.
"""
from common import *
import argparse,gzip
from collections import Counter
DEST=ROOT/'12_robustness'/'registration'
XT=ROOT/'10_crosstalk_validation'
SCENARIOS={'nominal':(1.,1.,0.),'pitch_minus':(1.,.98,0.),'pitch_plus':(1.,1.02,0.),
    'xy_minus':(.999,1.,0.),'xy_plus':(1.001,1.,0.),
    'offset_025':(1.,1.,.25),'offset_050':(1.,1.,.5),'offset_100':(1.,1.,1.),'offset_200':(1.,1.,2.)}
def read_events(tag):
    # No excluded pair beyond 100 um can cross either threshold under these shocks.
    stats=jread(XT/(tag+'_metrics.json'))
    n=stats['pieces_in_screen'];z=np.empty((n,11))
    with gzip.open(S/'pairs'/tag/'events.csv.gz','rt') as f:
        it=csv.DictReader(f)
        for j,a in enumerate(it):
            dz=abs(float(a['z1'])-float(a['z2']))*1000
            xy=math.hypot(float(a['x1'])-float(a['x2']),float(a['y1'])-float(a['y2']))*1000
            flat=a['kind_i']==a['kind_j']=='flat'
            case=0 if flat and dz<1.e-5 else 1 if flat else 2
            z[j]=[a['i'],a['j'],a['part_i'],a['part_j'],case,a['lo_um'],a['hi_um'],xy,dz,
                  a['kind_i'] not in ('flat','transition') or a['kind_j'] not in ('flat','transition'),a['directed_angle_deg']]
    assert j+1==n and (z[:,0]<z[:,1]).all()
    assert max(abs(np.hypot(z[:,7],z[:,8])-z[:,6]))<.00001
    pair=z[:,0].astype(int)*1025+z[:,1].astype(int)
    assert len(np.unique(pair))*2==stats['within_screen']
    return z
def evaluate(tag):
    z=read_events(tag);i,j,pi,pj,c,lo,hi,xy,dz,spec,angle=z.T
    uid=i.astype(int)*1025+j.astype(int)
    limit=np.where(c==0,80.,50.)
    n=len(i)
    assert np.min(hi-limit)>-1.e-4 and np.max(hi-lo)<.0251
    kinds={'fixed_plane':c==0,'between_flat_levels':c==1,'with_lift':c==2,'spatial_subset':spec==1,
           'all':np.ones(n,dtype=bool)}
    def count(m):return int(np.unique(uid[m]).size)
    def channels(m):return len(np.unique(np.concatenate((i[m],j[m]))))
    out=[];examples=[];resolved=[]
    for name,(a,b,r) in SCENARIOS.items():
        assert min(a,b)*100.-2*r>80.
        # Centreline bound under diag(a,a,b); if both primitives are level,
        # |z_i-z_j| is constant so the transverse component also has a lower bound.
        lb=np.where(c!=2,np.hypot(a*np.sqrt(np.maximum(0.,lo**2-dz**2)),b*dz),min(a,b)*lo)
        ub=np.hypot(xy*a,dz*b)+.000003
        # Smallest separation attainable for this pair by independent displacement
        # balls (radius r in um). The perturbations differ from pair to pair.
        lb-=2*r;ub-=2*r
        assert (lb<ub+.00001).all()
        # Near the exact nominal rule, prior certification supplies the datum.
        if min(a,b)>=1. and r==0.:lb=np.maximum(limit-.0001,lb)
        # Use the exact, anisotropically transformed spans when first-pass
        # bounds straddle the tolerance (0.1 nm allowance on the centreline).
        if name!='nominal':
            from affine_distance import refine
            for kk in np.flatnonzero((lb<limit-.0001) & (ub>=limit-.0001)):
                hit=refine(tag,z[kk],a,b)
                left=hit['lo_um']-2*r;right=hit['hi_um']-2*r
                assert lb[kk]<right+.00001 and left<ub[kk]+.00001
                resolved.append(dict(board=tag,model=name,i=int(i[kk]),j=int(j[kk]),part_i=int(pi[kk]),part_j=int(pj[kk]),
                        before_low=lb[kk],before_high=ub[kk],limit_um=limit[kk],after_low=left,after_high=right,**hit))
                lb[kk]=left;ub[kk]=right
        for key,w in kinds.items():
            sure=w & (ub<limit-.0001)
            possible=w & (lb<limit-.0001)
            assert not np.any(sure & ~possible)
            if not w.any():continue
            cand=np.flatnonzero(w)
            ix=cand[np.argmin((ub-limit)[w])]
            ent=dict(board=tag,model=name,group=key,scale_xy=a,scale_z=b,offset_each_um=r,
              n_piece_pairs=int(w.sum()),n_route_pairs=count(w),
              critical_margin_lo_um=np.min((lb-limit)[w]),critical_margin_hi_um=np.min((ub-limit)[w]),
              min_distance_lo_um=np.min(lb[w]),min_distance_hi_um=np.min(ub[w]),
              witnessed_rule_shortfalls=count(sure),uncertain_additional=count(possible)-count(sure),
              possible_rule_shortfalls=count(possible),incident_routes_witnessed=channels(sure),
              incident_routes_possible=channels(possible),worst_pair=[int(i[ix]),int(j[ix])],
              individual_worst_case=(r>0),joint_yield=None)
            assert ent['uncertain_additional']>=0
            out.append(ent)
            seen=set()
            order=cand[np.argsort((ub-limit)[w],kind='stable')]
            for k in order:
                if uid[k] in seen:continue
                seen.add(uid[k])
                examples.append(dict(board=tag,model=name,group=key,rank=len(seen),i=int(i[k]),j=int(j[k]),
                  part_i=int(pi[k]),part_j=int(pj[k]),z_delta_um=dz[k],xy_delta_um=xy[k],rule_um=limit[k],
                  nominal_lo_um=lo[k],nominal_hi_um=hi[k],trial_lo_um=lb[k],trial_hi_um=ub[k],
                  witness_margin_um=ub[k]-limit[k],nominal_directed_angle_deg=angle[k],
                  spatial=bool(spec[k])))
                if len(seen)>=10:break
    if resolved:cwrite(DEST/(tag+'_refined.csv'),resolved)
    cwrite(DEST/(tag+'_margin.csv'),out)
    cwrite(DEST/(tag+'_margin_examples.csv'),examples)
    for r in out:
        if r['group']=='all':
            print(tag,r['model'],round(r['critical_margin_hi_um'],5),r['witnessed_rule_shortfalls'],
                   r['uncertain_additional'],r['incident_routes_witnessed'],flush=True)
    return out
if __name__=='__main__':
    for tag in sys.argv[1:] or ['Z1778','Z2177']:evaluate(tag)
    cwrite(DEST/'clearance_sensitivity.csv',[r for p in sorted(DEST.glob('*_margin.csv')) for r in cread(p)])

