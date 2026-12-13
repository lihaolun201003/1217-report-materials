"""Same-pose local substitutes at the 22 active turns on Z1778 and Z2177.

The rest of the board is frozen. No alternative enters the 9427-option
MILP. Geometric feasibility of the isolated S curves is not permission to
replace a route. The original through-ramp grammar and clearance are checked
independently after insertion in the unchanged board, one site at a time.
"""
from gaps import *
from sweep import design, SW
from postbeam import NR
from copy import deepcopy
ALT=SW/'installed_sites'
def straight(p,q):
    assert abs(p[2]-q[2])<1.e-8
    return dict(kind='flat',z_mm=round(p[2],6),primitives=[dict(kind='line',p0=list(p[:2]),p1=list(q[:2]))])
def local(site,kind,ramp=(2.,4.)):
    a=site['stats'];p=np.array(a['start_mm']);q=np.array(a['end_mm'])
    u=np.array(a['t_in']);v=np.array(a['t_out'])
    theta=a['theta_xy_net_deg'];h=round(a['dz_um'])
    assert abs(theta)>1. and abs(h-a['dz_um'])<1.e-6 and abs(a['theta_xy_abs_deg']-abs(theta))<1.e-6
    # F must use 15 mm vertical arcs, even if its comparator was 17 mm.
    R=15. if kind=='F' else round(a['r_min_mm'],9)
    base=design(abs(theta),h,R,kind,*ramp)
    z=np.array([0.,0.,1.])
    M=np.column_stack([unit(u+v),unit(v-u),z])
    assert np.max(abs(M.T@M-np.eye(3)))<1e-8
    assert math.dist(M@base['stats']['t_in'],u)<1.e-8 and math.dist(M@base['stats']['t_out'],v)<1.e-8
    du=(q-p)-M@base['stats']['end_mm']
    x,y=np.linalg.solve(np.column_stack([u,v])[:2,:],du[:2])
    note=dict(radius_mm=R,free_before_mm=x,free_after_mm=y,run_mm=ramp[0] if kind=='F' else None,
              peak_to_through_angle_ratio=ramp[1] if kind=='F' else None)
    if min(x,y)<=1.e-7:return None,dict(note,reason='short_leg')
    origin=p+u*x
    groups=[]
    for t in base['analytic']:
        def tr(w):return (origin+M@w).tolist()
        g1=dict(kind=t['kind'],start=tr(t['p']),end=tr(t['q']))
        if t['center'] is not None:g1.update(center=tr(t['center']),radius_mm=R,sweep_rad=t['angle_rad'])
        groups.append(g1)
    assert math.dist(groups[-1]['end'],q-v*y)<1.e-7
    if kind=='E':
        pieces=[dict(kind='line3',start=p.tolist(),end=groups[0]['start']),*groups,
                  dict(kind='line3',start=groups[-1]['end'],end=q.tolist())]
        body=[dict(kind='skew_turn',pieces=pieces)]
    else:
        middle=abs(groups[-3]['end'][2]-groups[2]['start'][2])
        note['central_dz_mm']=middle
        if middle<max(.05,.25*abs(h)/1000)-1.e-7 or abs(base['mid_slope'])<.0005-1.e-7:
            return None,dict(note,reason='through_rule')
        body=[straight(p,groups[0]['start']),dict(kind='through_ramp',pieces=groups),straight(groups[-1]['end'],q)]
    return body,dict(note,reason='fit')
def classic(site):
    a=site['stats'];p=np.array(a['start_mm']);q=np.array(a['end_mm'])
    u=np.array(a['t_in']);v=np.array(a['t_out'])
    theta=math.radians(a['theta_xy_net_deg'])
    h=round(a['dz_um']);assert abs(h)%50==0
    Z=np.array([0.,0.,1.])
    # Smaller increment first. A single specified split, not a search.
    h1=math.copysign((abs(h)//100)*.05,h);h2=h*.001-h1
    R=15.
    legs=np.linalg.solve(np.column_stack([u,v])[:2,:],(q-p)[:2])-R*math.tan(abs(theta)/2)
    note=dict(radius_mm=R,h1_um=h1*1000,h2_um=h2*1000)
    if min(abs(h1),abs(h2))<.04999:return None,dict(note,reason='one_pitch')
    s,t=[math.sqrt(4*R*abs(z)-z*z) for z in (h1,h2)]
    x,y=legs-[s,t];note.update(free_before_mm=x,free_after_mm=y)
    if min(x,y)<=1.e-7:return None,dict(note,reason='short_leg')
    body=[]
    def trans(start,d,dh):
        a=math.acos(1.-abs(dh)/(2*R));foot=2*R*math.sin(a)
        end=start+d*foot+Z*dh
        body.append(dict(kind='transition',start=list(start[:2]),end=list(end[:2]),direction=list(d[:2]),
                  z0=round(start[2],6),z1=round(end[2],6),dz_mm=dh,radius_mm=R,footprint_mm=foot,theta_rad=a,length_mm=2*R*a))
        return end
    body.append(straight(p,p+u*x))
    f=trans(p+u*x,u,h1)
    w=f+(u+v)*R*math.tan(abs(theta/2))
    c=f+np.cross(Z,u)*R*np.sign(theta)
    body.append(dict(kind='flat',z_mm=round(f[2],6),primitives=[dict(kind='arc',p0=list(f[:2]),p1=list(w[:2]),
           center=list(c[:2]),radius=R,start_angle=math.atan2(f[1]-c[1],f[0]-c[0]),sweep=theta)]))
    end=trans(w,v,h2)
    assert math.dist(end+v*y,q)<1.e-7
    body.append(straight(end,q))
    return body,dict(note,reason='fit')
def generate():
    data=jread(G/'centerlines.json');occ=cread(G/'occurrences.csv')
    db={};audit=[];count=Counter()
    for tag in ['Z1778','Z2177']:
        rr=routes(BOARDS[tag]);idx=board_idx(rr)
        for r in occ:
            if r['board']!=tag:continue
            site=data[r['id']];a=site['stats'];i=int(r['route_id']);k=int(r['part'])
            if abs(a['theta_xy_net_deg'])<1.:continue
            count[tag]+=1
            cur='E' if site['kind']=='skew_turn' else 'F'
            route=rr[i-1]
            assert key(route['parts'][k])==r['id']
            for family in ['E' if cur=='F' else 'F']+(['D'] if tag=='Z1778' else []):
                for run,ratio in ([(2.,4.),(1.,4.),(.5,4.),(.5,2.),(.2,1.25)] if family=='F' else [(None,None)]):
                    if family=='D':body,note=classic(site)
                    else:body,note=local(site,family,(run,ratio))
                    name='alt_'+tag+'_'+str(i)+family
                    q=dict(id=name,board=tag,route_id=i,part=k,source_id=r['id'],original_family=cur,
                       other_family=family,angle_deg=a['theta_xy_net_deg'],height_um=a['dz_um'],**note)
                    audit.append(q)
                    if body is None:continue
                    m=derive(body)
                    pe=max(math.dist(a[t],m['stats'][t]) for t in ['start_mm','end_mm'])
                    te=max(math.dist(a[t],m['stats'][t]) for t in ['t_in','t_out'])
                    assert max(pe,te)<1.e-7 and abs(m['stats']['travel_um']-a['travel_um'])<1.e-5
                    alt=dict(route,parts=route['parts'][:k]+body+route['parts'][k+1:])
                    spans=list(expand(alt))
                    report=solve.profile(alt,spans,route)
                    pieces=[x for x in spans if k<=x.tag[1]<k+len(body)]
                    clash=idx.clashes(pieces,margin=.05)
                    dist=nearest(idx,pieces)
                    if dist['upper_um']<45 or i in (697,701):dist=nearest(idx,pieces,eps=.0000001)
                    q.update(position_error_mm=pe,tangent_error=te,installed_mm=a['length_mm'],new_mm=m['stats']['length_mm'],
                             new_slope=m['stats']['max_abs_slope'],clearance_pass=not clash,**dist)
                    assert name not in db
                    db[name]=dict(metadata=q,body=body,profile=report,**m)
                    print(name,'clear',not clash,'nearest',round(q['upper_um'],4),'um',flush=True)
                    break
        del rr,idx
    assert count=={'Z1778':11,'Z2177':11}
    cwrite(ALT/'site_feasibility.csv',audit);jwrite(ALT/'site_geometry.json',db,None)
    print('generated',len(db),Counter((v['metadata']['other_family'],v['metadata']['clearance_pass']) for v in db.values()))
    return db


def tasks(db):
    from study_jobs import job
    preferred={741,637,593,897,612,642,697,701}
    order=sorted(db,key=lambda k:(not db[k]['metadata']['clearance_pass'],db[k]['metadata']['route_id'] not in preferred,k))
    return [job(key,db[key]['sequence'],tier,kind='site_control') for tier in ['M','F'] for key in order
            if tier=='M' or db[key]['metadata']['route_id'] in preferred]
def local_and_through(db,labels):
    # Circuit (isolated route) and local windows are simulated separately.
    from sem_routes import CONFIGS,Solver,encode,CACHE,guard,output,cache_ok
    geo=jread(G/'centerlines.json')
    for label in labels:
        cfg=CONFIGS[label];identity=encode(cfg)
        proof=jread(CACHE/'controls'/(label+'.json'))
        assert identity==proof['identity'] and all(r['passed_reference'] for r in proof['records'])
        guard();solver=Solver(cfg,cache=True,save_min=1)
        assert abs(solver.info['beat_um']-proof['guide']['beat_um'])<1.e-7
        def sim(z):
            guard()
            seq=z['sequence'];key=uid(seq)
            f=output(label,key)
            if not cache_ok(f,key,identity):
                f=CACHE/'site_controls'/label/(key[:24]+'.json')
                if not cache_ok(f,key,identity):
                    r=solver.run(seq,detail=False)
                    assert r['maximum_step_gain']<1.e-7 and r['rounding_integral_rad']<1.e-9
                    jwrite(f,dict(seq_key=key,identity=identity,result=r),None)
            r=jread(f)['result']
            assert abs(z['stats']['length_mm']*1000-r['length_um'])<1.e-5
            return dict(length_mm=z['stats']['length_mm'],fund_db=r['fund_db'],guided_db=r['guided_db'],sha=sha(f),
                        seq_key=key,path=f.relative_to(S).as_posix())
        out=[]
        for tag in ['Z1778','Z2177']:
            rr=routes(BOARDS[tag])
            for name,c in db.items():
                q=c['metadata']
                if tag!=q['board']:continue
                i=q['route_id'];k=q['part'];u=rr[i-1]['parts']
                x=derive(u);y=derive(u[:k]+c['body']+u[k+1:])
                for view,a,b in [('local',geo[q['source_id']],c),('whole',x,y)]:
                    src=sim(a);test=sim(b)
                    out.append(dict(id=name,level=label,view=view,**{'source_'+w:v for w,v in src.items()},
                                       **{'trial_'+w:v for w,v in test.items()}))
                if len(out)%10==0:print(utc(),label,len(out),flush=True)
            del rr
        cwrite(ALT/('site_'+label+'.csv'),out)
        del solver
def summarize(db,labels,final):
    by={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    sem=[r for z in labels if (ALT/('site_'+z+'.csv')).exists() for r in cread(ALT/('site_'+z+'.csv'))]
    rows=[];summary=[]
    for key,rec in db.items():
        q=rec['metadata']
        name=q['source_id']
        for scope in ['fund','guided']:
            obs={}
            for r in sem:
                if key!=r['id']:continue
                obs[r['level'],r['view']]=[float(r['source_'+scope+'_db']),float(r['trial_'+scope+'_db'])]
            for t in ['M','F']:
                if (key,t) in by and (name,t) in by:
                    obs['BP_'+t,'local']=[float(by[u,t][scope+'_db']) for u in [name,key]]
            dp=(q['new_mm']-q['installed_mm'])*.005
            sign=1 if q['other_family']=='F' else -1 if q['other_family']=='E' else None
            meta={k:q[k] for k in ('id','board','route_id','part','original_family','other_family','clearance_pass','lower_um','upper_um','nearest_route')}
            for (level,view),(s,t) in obs.items():
                rows.append(dict(**meta,source_id=name,scope=scope,level=level,view=view,installed_db=s,trial_db=t,
                      delta_db=t-s,delta_prop_db=dp,delta_including_prop_db=t-s+dp,
                      F_minus_E_db=None if sign is None else sign*(t-s),F_minus_E_total_db=None if sign is None else sign*(t-s+dp)))
            for view in ('local','whole'):
                vals={l:t-s+dp for (l,v),(s,t) in obs.items() if v==view}
                if not vals:continue
                if final:assert len(vals)>=(3 if view=='local' else 2)
                lo=min(vals.values());hi=max(vals.values())
                summary.append(dict(**meta,scope=scope,view=view,n=len(vals),low_delta_including_prop_db=lo,high_delta_including_prop_db=hi,
                      trial_lower_all=hi<-.005,trial_higher_all=lo>.005,**{l+'_delta_db':dv for l,dv in vals.items()}))
    if final:
        assert len(summary)==4*len(db)
        assert len(rows)==2*(len(tasks(db))+len(labels)*2*len(db))
        assert all((q['id'],'M') in by for q in summary)
    cwrite(ALT/'site_contrasts.csv',rows);cwrite(ALT/'site_ranges.csv',summary)
    for level in sorted(set(q['level'] for q in rows)):
        for view in ['local','whole']:
            q=[r['F_minus_E_total_db'] for r in rows if r['scope']=='fund' and r['view']==view and r['level']==level and r['F_minus_E_db'] is not None]
            if q:print(level,view,'F-E lower',sum(x<0 for x in q),'/',len(q),'avg min max',np.round([mean(q),min(q),max(q)],7),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--geometry',action='store_true')
    p.add_argument('--sem',action='store_true')
    p.add_argument('--native',action='store_true')
    p.add_argument('--analyze',action='store_true')
    p.add_argument('--final',action='store_true')
    p.add_argument('--labels',nargs='+',default=['s28w','h28w'])
    args=p.parse_args()
    db=generate() if args.geometry else jread(ALT/'site_geometry.json')
    jobs=tasks(db)
    print('native jobs',len(jobs),sum(r['settings']['length_um']/r['settings']['dz'] for r in jobs),flush=True)
    if args.sem:local_and_through(db,args.labels)
    if args.analyze or args.final:summarize(db,args.labels,args.final)
    if args.native:
        from native_controls import serial
        serial(jobs,'site_alternatives',slot=14,solver_cap=12)

