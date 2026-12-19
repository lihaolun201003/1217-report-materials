"""Year/board-specific source-normal frames for the 14 requested and two added contacts."""
from board_base import *
from angular_geometry import Curve,dot
import numpy as np
from numpy.linalg import norm
TARGET=JOB/'targets'
def submit():
    return feed('native_case_frames',[('local_axes','local_axes.py',[],['axes.csv','cases.json','checks.json','sources.csv',
         'Z1778_396_393.csv','Z1778_741_713.csv','O2_741_713.csv','Z2177_637_452.csv'],
        dict(lane='post',priority=7.3,ram=343,deps=['board_targets','board_arc_geometry']))])
def frame(q):
    return np.stack([q[1],q[2],q[3]],axis=2)
def curves(a):return Curve(a,list(range(len(a['analytic']))))
def axis(q,i,s):
    p=q['analytic'][int(i)];c=Curve(q,[int(i)])
    v=c.at(np.array([s]))
    return v[0][0],frame(v)[0],np.array([v[4][0],v[5][0]]),p
def solve(C,s0,P,H,z):
    # World-space arc intersections with the fixed source-normal planes.
    p,x,y,t,*_=C.at(np.array([s0]))
    speed=t[0]@H[:,2]
    trial=s0+(z-(p[0]-P)@H[:,2])/speed
    for j in range(7):
        v=C.at(trial);delta=(v[0]-P)@H[:,2]-z;der=v[3]@H[:,2]
        assert min(abs(der))>.48
        if max(abs(delta))<1.e-7:break
        trial-=delta/der
    assert max(abs(delta))<1.e-6
    return trial,(v[0]-P)@H,H.T@frame(v),np.stack((v[4],v[5]),axis=1)
def main():
    routes=jread(TARGET/'routes_analytic.json');pairs=cread(TARGET/'directed_14.csv')
    files=[Path(__file__),HERE/'angular_geometry.py',HERE/'board_base.py',TARGET/'directed_14.csv',TARGET/'routes_analytic.json',
       TARGET/'task.json',JOB/'arc_geometry/task.json']
    sites=[]
    for r in pairs:
        a,b=routes[r['board']][r['source']],routes[r['board']][r['receiver']]
        assert a['route_sha256']==r['source_hash']and b['route_sha256']==r['receiver_hash']
        sites.append((r['board'],a,b,int(r['piece_i']),int(r['piece_j']),1000.*float(r['source_s0_mm']),1000.*float(r['receiver_s_at_source0_mm']),float(r['gap_um']),r['selection']))
    for src in (169,124):
        path=JOB/f'arc_geometry/pair{src}.json';files.append(path);r=jread(path)
        sites.append(('O2',r['a'],r['b'],r['ia'][0],r['ib'][-1],r['s_ref_um'],r['t_ref_um'],r['anchor_gap_um'],r['selection']))
    result={};rows=[];err=[]
    for tag,a,b,ia,ib,s,t,gap,selection in sites:
        name=f"{tag}_{a['id']}_{b['id']}"
        P,H,K,left=axis(a,ia,s);Q,V,W,right=axis(b,ib,t);d=(Q-P)@H;M=H.T@V
        more=abs(norm(d)-gap);err.append(more);assert more<.0001,(name,more)
        assert norm(H.T@H-np.eye(3))<1.e-7 and norm(V.T@V-np.eye(3))<1.e-7
        sense=1 if M[2,2]>0 else -1
        yaw=np.rad2deg(np.arccos(np.clip(M[2,2],-1.,1.)))
        flat=np.diag([sense,1,sense]);width=np.array([[-3.5,-3.5],[-3.5,3.5],[3.5,3.5],[3.5,-3.5]])
        rec=dict(board=tag,source=a['id'],receiver=b['id'],selection=selection,
          source_hash=a['route_sha256'],receiver_hash=b['route_sha256'],source_s_um=s,receiver_s_um=t,world_origin_um=P.tolist(),
          source_axes_columns_world=H.tolist(),receiver_station_world_um=Q.tolist(),receiver_axes_columns_world=V.tolist(),
          receiver_anchor_in_source_um=d.tolist(),receiver_axes_columns_in_source=M.tolist(),
          receiver_effective_axes_columns_in_source=(M@flat).tolist(),source_curvature_per_um=K.tolist(),
          receiver_curvature_per_um=W.tolist(),receiver_effective_curvature_per_um=(W*[sense,1]).tolist(),
          source_primitive=left,receiver_primitive=right,nominal_heading_deg=yaw,smaller_heading_deg=min(yaw,180.-yaw),
          nominal_direction=sense,forward_branch_reaches='OUT'if sense==1 else'IN',core_half_width_um=3.5)
        row=dict(board=tag,source=a['id'],receiver=b['id'],key=name,selection=selection,
            source_s_um=s,receiver_s_um=t,dx_um=d[0],dy_um=d[1],dz_um=d[2],gap_um=norm(d),
            receiver_Tx=M[0,2],receiver_Ty=M[1,2],receiver_Tz=M[2,2],source_kx_um_inv=K[0],source_ky_um_inv=K[1],
            receiver_kx_um_inv=W[0],receiver_ky_um_inv=W[1],nominal_deg=yaw,acute_deg=min(yaw,180.-yaw),terminal=rec['forward_branch_reaches'],
            source_piece=ia,receiver_piece=ib,source_primitive=left['kind'],receiver_primitive=right['kind'],
            world_source_z_um=P[2],world_receiver_z_um=Q[2],profile=None,absolute_valid=False)
        if name in ('Z1778_396_393','Z1778_741_713','O2_741_713','Z2177_637_452','O2_169_365','O2_124_122'):
            z=np.unique(np.r_[np.arange(-2000.,2001.,2.),np.arange(-300.,300.01,.5)])
            if a['id']in (124,169):z=np.r_[np.arange(-3450.,-2000.,2.),z[z<=1150.]]
            sa,A,E,k1=solve(curves(a),s,P,H,z);tb,B,F,k2=solve(curves(b),t,P,H,z)
            F0=F@flat;local=F0[:,:2,:2]-F0[:,:2,2,None]*F0[:,None,2,:2]/F0[:,2,2,None,None]
            area=np.linalg.det(local)
            assert min(area)>.99
            out=[]
            for j,q in enumerate(z):
                v=dict(z_um=q,source_s_um=sa[j],receiver_s_um=tb[j],source_x_um=A[j,0],source_y_um=A[j,1],
                  receiver_x_um=B[j,0],receiver_y_um=B[j,1],center_gap_um=norm(A[j]-B[j]))
                for label,mat in [('S',E[j]),('R',F[j]),('Q',F0[j])]:
                    for k,key in enumerate('XYT'):
                        for h,c in enumerate('xyz'):v[label+'_'+key+c]=mat[h,k]
                for k,(x0,y0)in enumerate(width@local[j].T+B[j,:2]):
                    v[f'R_corner{k}_x_um']=x0;v[f'R_corner{k}_y_um']=y0
                out.append(v)
            cwrite(name+'.csv',out);row['profile']=name+'.csv';rec['profile']=name+'.csv'
        rows.append(row);result[name]=rec
    cwrite('axes.csv',rows);jwrite('cases.json',result);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(cases=len(rows),profiles=sum(bool(r['profile'])for r in rows),max_anchor_replay_um=max(err),
       coordinates='All lengths um unless a primitive key uses mm. World = origin + H @ [x,y,z]. H is the source X,Y,T at the anchor. Fixed-z planes at the source anchor, not a moving chart.',
       signs='S source frame. R receiver in its own IN to OUT orientation. Q receiver with simultaneous X,T reversal if needed to point along positive z. Y unchanged.',
       cross_sections='Corner columns use the first-order tangent-plane intersection of the actual 7 by 7 um square with a fixed z plane. A true arc retains curvature across its aperture.',
       absolute_valid=False))
if __name__=='__main__':main()
