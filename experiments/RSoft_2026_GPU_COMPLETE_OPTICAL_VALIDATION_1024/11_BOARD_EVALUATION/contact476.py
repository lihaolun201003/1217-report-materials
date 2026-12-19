"""Z1778 476 to 455, a single common normal downstream of a two-arc vertical drop."""
from board_base import *
from arc_pair import Curve,dot,Engine,propagate,get,packaged,table,MODE,norm,np,lru_cache
from local_axes import frame
from terminal_pair import plane
from scipy.optimize import brentq
GE=JOB/'contact476_geometry'
ANCHOR=2250.
SPAN=2.*ANCHOR
SOURCE=476
RECEIVER=455
TIERS={'C':(.35,1.,28.,12.5,0),'M':(.25,1.,28.,12.5,0),'W':(.25,1.,36.,12.5,0),'P':(.25,1.,28.,12.5,2),
       'F':(.25,.5,28.,6.25,0),'U':(.2,.5,28.,6.25,0)}
def name(tier,stage):return f'contact476_{tier}_{stage}'
def path(tier,stage):return JOB/name(tier,stage)
def record():return jread(GE/'pair.json')
def axes(rec):
    return Curve(rec['a'],[5]),Curve(rec['b'],[8,9,10,11])
def project(rec,z,straight=False):
    z=np.asarray(z,dtype=float)
    sa=rec['source_start_um']+z
    src,rx=axes(rec);a=src.at(sa)
    assert np.max(abs(a[4]))==0 and np.max(abs(a[5]))==0
    t=rec['receiver_anchor_um']+(z-ANCHOR)
    if straight:
        b=rx.at(np.full(len(z),rec['receiver_anchor_um']))
        delta=dot(a[0]-b[0],a[3])/dot(b[3],a[3]);t=rec['receiver_anchor_um']+delta
        pos=b[0]+b[3]*delta[:,None]
        k=np.zeros((len(z),2))
    else:
        for j in range(6):
            b=rx.at(t);f=dot(b[0]-a[0],a[3]);dt=dot(a[3],b[3])
            assert min(dt)>.99
            if max(abs(f))<1.e-8:break
            t-=f/dt
        pos=b[0];k=np.column_stack([b[4],b[5]])
    S=frame(a);V=S.transpose(0,2,1)@frame(b)
    d=(S.transpose(0,2,1)@(pos-a[0])[:,:,None])[:,:,0]
    assert max(abs(d[:,2]))<1.e-6 and min(V[:,2,2])>.99
    tangent=V[:,:2,2]/V[:,2,2,None];grad=dot(d[:,:2],tangent)
    return dict(z=z,s=sa,t=t,P=np.zeros_like(d[:,:2]),Q=d[:,:2],U=np.repeat(np.eye(3)[None,:,:],len(z),axis=0),V=V,
         k=k,x_world=a[0],y_world=pos,derivative_half_squared=grad,tangent=tangent,gap=norm(d[:,:2],axis=1))
def cuts(rec):
    a,b=axes(rec)
    P,X,Y,T,*_=a.at(np.array([rec['source_start_um']]))
    J=b.at(b.cuts)[0]
    return np.r_[0.,(J-P[0])@T[0],SPAN]
def sample(rec,h,straight):
    knots=cuts(rec);z=[0.]
    for a,b in zip(knots,knots[1:]):
        n=int(np.ceil((b-a)/h-1.e-10));z.extend(np.linspace(a,b,n+1)[1:])
    z=np.array(z)
    v=project(rec,z,straight);mid=project(rec,.5*(z[:-1]+z[1:]),straight)
    width,err,_=plane(mid['V']);e=norm(.5*(v['Q'][1:]+v['Q'][:-1])-mid['Q'],axis=1)
    assert max(e)<.003 and max(err)<.03
    v.update(width=width,rectangle_error=err,chord_error=e)
    return v
def rows(v,case):
    return [dict(model=case,z_um=z,source_um=v['s'][j],receiver_um=v['t'][j],dx_um=v['Q'][j,0],dy_um=v['Q'][j,1],
      gap_um=v['gap'][j],dx_dz=v['tangent'][j,0],dy_dz=v['tangent'][j,1],dkx_um_inv=v['k'][j,0],dky_um_inv=v['k'][j,1],
      tangent_x=v['V'][j,0,2],tangent_y=v['V'][j,1,2],tangent_z=v['V'][j,2,2],
      world_source_z_um=v['x_world'][j,2],world_receiver_z_um=v['y_world'][j,2])for j,z in enumerate(v['z'])]
def geometry():
    tag='Z1778';q,C=get(tag);routes=load(tag);a=packaged(routes[SOURCE-1]);b=packaged(routes[RECEIVER-1])
    assert a['id']==SOURCE and b['id']==RECEIVER
    i=int(np.flatnonzero((q['source']==SOURCE)&(q['receiver']==RECEIVER)).item());j=q['reverse_row0'][i]
    s0=q['station_um'][i];t0=q['station_um'][j]
    rec=dict(board=tag,source=SOURCE,receiver=RECEIVER,trace_row0=i,reverse_row0=j,source_hash=a['route_sha256'],receiver_hash=b['route_sha256'],
        source_anchor_um=s0,receiver_anchor_um=t0,source_start_um=s0-ANCHOR,source_end_um=s0+ANCHOR,receiver_length_um=C.L[RECEIVER],
        anchor_gap_um=q['gap_um'][i],angle_deg=q['angle_deg'][i],a=a,b=b,terminal='OUT')
    extrema=JOB/'contacts2_Z1778_C';ref=JOB/'node_first_C';z0=JOB/'curve_review_03'
    files=[Path(__file__),HERE/'board_base.py',HERE/'target_pairs.py',HERE/'local_axes.py',HERE/'angular_geometry.py',HERE/'trace_operator.py',
       HERE/'terminal_pair.py',BOARDS[tag],JOB/'traj_geom_Z1778/curve.npz',JOB/'traj_geom_Z1778/task.json',
       *(extrema/f for f in ('groups.csv','extrema.csv','task.json')),ref/'board.csv',ref/'task.json',z0/'summary.csv',z0/'task.json']
    def match(row):return row['board']==tag and int(row['source'])==SOURCE and int(row['receiver'])==RECEIVER
    audit,=[r for r in cread(extrema/'groups.csv')if match(r)]
    assert int(audit['own_minima'])==int(audit['other_minima'])==1
    peak,=[r for r in cread(ref/'board.csv')if r['board']==tag and r['chart']=='source'and r['case']=='all']
    assert match(peak)
    ref_rows=[r for r in cread(z0/'summary.csv')if match(r)];assert len(ref_rows)==2
    p=project(rec,np.arange(SPAN+1.));ctrl=project(rec,p['z'],True);knots=cuts(rec);assert all(np.diff(knots)>0.)and knots[-2]<ANCHOR
    assert np.all(np.diff(p['t'])>0.)
    # The gap derivative is evaluated independently from the two full closest-point charts.
    derivative=p['derivative_half_squared'];lo=np.where(derivative< -1.e-7)[0];hi=np.where(derivative>1.e-7)[0]
    assert len(lo)+len(hi)>=len(derivative)-1 and max(lo)<min(hi)
    i=int(ANCHOR);assert abs(p['gap'][i]-rec['anchor_gap_um'])<1.e-6
    assert min(p['gap'][0],p['gap'][-1])>140. and np.min(ctrl['gap'])>49.999
    assert max(abs(p['Q'][-1]-ctrl['Q'][-1]))<1.e-7
    assert abs(p['t'][-1]-ctrl['t'][-1])<1.e-6
    rec.update(receiver_start_um=p['t'][0],receiver_end_um=p['t'][-1],knots_um=knots.tolist(),nominal_minima=1,
       synthetic='Continuation of the final receiver tangent upstream. Same downstream endpoint, original change stations retained as chord breaks.',
       immediate_maximum=peak)
    jwrite('pair.json',rec);np.savez_compressed('geometry.npz',**p);np.savez_compressed('straight.npz',**ctrl)
    cwrite('profile.csv',rows(p,'real')+rows(ctrl,'synthetic_straight'))
    a0=project(rec,knots);a1=project(rec,knots,True)
    events=[]
    for j,label in enumerate(['start','line_to_drop','curvature_sign_change','drop_to_line','exit']):
        events.append(dict(event=label,z_um=knots[j],source_um=a0['s'][j],receiver_um=a0['t'][j],control_receiver_coordinate_um=a1['t'][j],
            real_dx_um=a0['Q'][j,0],real_dy_um=a0['Q'][j,1],control_dx_um=a1['Q'][j,0],control_dy_um=a1['Q'][j,1],
            real_height_um=a0['y_world'][j,2],control_height_um=a1['y_world'][j,2],real_gap_um=a0['gap'][j],control_gap_um=a1['gap'][j]))
    cwrite('joins.csv',events);cwrite('selection.csv',ref_rows);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,source=SOURCE,receiver=RECEIVER,trace_row0=rec['trace_row0'],closest_points_in_each_chart=1,
       starts_same_layer=True,projected_crossing_gap_um=p['gap'][i],entry_gap_um=p['gap'][0],exit_gap_um=p['gap'][-1],
       direction='IN to nominal OUT',actual_receiver='Straight, vertical arc, opposite vertical arc, straight.',
       control='Artificial backward extension of the last straight. It preserves both line-to-arc boundaries and the intervening join as station labels.',
       absolute_valid=False))
    print(events,flush=True)
def state(n):
    d=record();v=table(GE/'geometry.npz');e=Engine(n);e.z.get=lru_cache(maxsize=5)(e.z.get)
    B=e.z.B;s=v['s'];t=v['t'];f=propagate(e,d['a'],s,'source');R=propagate(e,d['b'],t,'out')
    i=int(ANCHOR);delta=None
    files=[Path(__file__),HERE/'board_base.py',HERE/'states.py',HERE/'angle_history.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',
      GE/'task.json',GE/'pair.json',GE/'geometry.npz',MODE,JOB/'signed_gauge/overlap.csv']
    if n in (24,28):
        q,C=get('Z1778');j=q['broad_row0'][d['trace_row0']];p=JOB/'sresp_Z1778/powers.npz';files.extend([p,JOB/'traj_geom_Z1778/curve.npz'])
        with np.load(p)as g:
            assert int(g['source'][j])==SOURCE and int(g['receiver'][j])==RECEIVER
            delta=max(norm(f[i]-g[f'h{n}w_incident'][j]),norm(R[i]-g[f'h{n}w_receiver_suffix'][j]))
            assert delta<1.e-7,delta
    odd=norm(f[:,1:],axis=1)**2/norm(f,axis=1)**2
    rows0=[]
    for j in sorted(set([0,i,len(s)-1,*[round(k)for k in d['knots_um']]])):
        rows0.append(dict(board=d['board'],level=n,source=SOURCE,receiver=RECEIVER,z_um=v['z'][j],source_um=s[j],receiver_um=t[j],
           power=norm(f[j])**2,odd_fraction=odd[j],X_relative_deg=np.angle(f[j,1]*f[j,0].conj(),deg=True),
           Y_relative_deg=np.angle(f[j,2]*f[j,0].conj(),deg=True),suffix_norm=norm(R[j],2),absolute_valid=False))
    np.savez_compressed('states.npz',carrier=B,s_um=s,t_um=t,incident=f,receiver_suffix=R,
      carrier_in=np.exp(1j*B*(s+100.)),carrier_out=np.exp(1j*B*(d['receiver_length_um']-t+100.)))
    cwrite('checkpoints.csv',rows0);cwrite('operators.csv',e.log.values());cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(level=n,samples=len(s),entry_power=norm(f[0])**2,entry_odd_fraction=odd[0],exit_odd_fraction=odd[-1],
      replay_error=delta,source='Actual isolated emitter cut. Carrier and three complex amplitudes are stored separately.',
      receiver='True isolated suffix operator for the real receiver. At the exit its center, tangent and downstream path also coincide with the synthetic straight case.',
      omissions='No full residual or polarization in this scalar three-mode launch.',absolute_valid=False))
    print(n,rows0[0],flush=True)
def start():
    jobs=[('contact476_geometry','contact476.py',['geometry'],['pair.json','checks.json','profile.csv','joins.csv','geometry.npz','straight.npz','selection.csv','sources.csv'],
       dict(lane='post',priority=8.61,ram=402,deps=['board_node_first_C','board_curve_review_03','board_contacts2_Z1778_C']))]
    for j,n in enumerate([28,24,32]):
        jobs.append((f'contact476_history_{n}','contact476.py',[str(n)],['checks.json','operators.csv','states.npz','sources.csv','checkpoints.csv'],
          dict(lane='num',priority=12.008+.004*j,ram=740 if n<32 else 965,group='board_true_core',limit=3,
            deps=['board_contact476_geometry','board_signed_gauge','board_sresp_Z1778'])))
    return feed('contact476_pre',jobs)
if __name__=='__main__':
    if sys.argv[1]=='geometry':geometry()
    else:state(int(sys.argv[1]))
