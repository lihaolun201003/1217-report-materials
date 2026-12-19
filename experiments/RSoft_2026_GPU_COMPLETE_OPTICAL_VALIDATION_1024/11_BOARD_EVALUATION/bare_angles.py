"""Exact straight extents on two sides of a common normal, from the analytic input routes."""
from board_base import *
from spatial import derive
import numpy as np
from numpy.linalg import norm
TAGS=((742,738),(221,162),(578,602),(650,678),(738,742),(162,221))
def job():
    return feed('bare_angles',[('bare_angles','bare_angles.py',[],
       ['straight.csv','coordinates.csv','checks.json','sources.csv'],
       dict(lane='post',priority=9.1,ram=205,deps=['board_sresp_O2']))])
def run():
    tag='O2';routes=load(tag);d=JOB/'sresp_O2'
    table={(int(r['source']),int(r['receiver'])):r for r in cread(d/'samples.csv')if r['level']=='h28w'}
    with np.load(d/'powers.npz',allow_pickle=False)as z:
        f=z['h28w_incident'];R=z['h28w_receiver_suffix']
    out=[];coord=[]
    for i,j in TAGS:
        if(i,j)not in table:continue
        r=table[i,j];pa=derive(routes[i-1]['parts'])['analytic'];pb=derive(routes[j-1]['parts'])['analytic']
        s=float(r['source_s_um']);q=float(r['receiver_s_um'])
        def hit(route,t):
            return next(p for p in route if p['s0_mm']*1.e3<=t<=p['s1_mm']*1.e3)
        a=hit(pa,s);b=hit(pb,q)
        if a['kind']!='line3'or b['kind']!='line3':
            assert(i,j)not in TAGS[:2];continue
        u=np.array(a['t']);v=np.array(b['t']);P=np.array(a['p'])*1.e3;Q=np.array(b['p'])*1.e3
        x=np.array(a['frame_x']);y=np.array(a['frame_y']);w=np.cross(u,v)
        aa,bb=np.linalg.lstsq(np.column_stack((u,-v)),Q-P,rcond=None)[0]
        p=P+aa*u;t=Q+bb*v;h=t-p
        assert max(abs(h@u),abs(h@v),abs(s-(a['s0_mm']*1.e3+aa)),abs(q-(b['s0_mm']*1.e3+bb)))<.001
        assert abs(norm(h)-float(r['nearest_um']))<1.e-5
        L=(a['s1_mm']-a['s0_mm'])*1.e3;M=(b['s1_mm']-b['s0_mm'])*1.e3
        angle=np.rad2deg(np.arctan2(v@x,v@u))
        assert abs(abs(angle)-float(r['angle_deg']))<1.e-6
        k=int(r['row0'])
        A=np.column_stack([u,x,y])
        data=dict(board=tag,source=i,receiver=j,source_straight_before_um=aa,source_straight_after_um=L-aa,
          receiver_straight_before_um=bb,receiver_straight_after_um=M-bb,dx_um=h@x,dy_um=h@y,dlong_um=h@u,
          angle_deg=abs(angle),signed_receiver_in_source_deg=angle,cos_angle=u@v,receiver_tx=v@x,receiver_ty=v@y,
          source_s_um=s,receiver_s_um=q,source_piece0=a['i'],receiver_piece0=b['i'],
          source_before=pa[a['i']-1]['kind']if a['i'] else 'input',source_after=pa[a['i']+1]['kind']if a['i']+1<len(pa)else 'output',
          receiver_before=pb[b['i']-1]['kind']if b['i'] else 'input',receiver_after=pb[b['i']+1]['kind']if b['i']+1<len(pb)else 'output',
          source_sha=archive_id(tag,routes[i-1]),receiver_sha=archive_id(tag,routes[j-1]),state_row0=k,
          incident_modals=json.dumps(np.stack((f[k].real,f[k].imag),axis=-1).tolist()),
          receiver_suffix=json.dumps(np.stack((R[k].real,R[k].imag),axis=-1).tolist()))
        out.append(data)
        for name,vals in [('source',a),('receiver',b)]:
            point=p if name=='source'else t
            for role,pos in [('start',np.array(vals['p'])*1.e3),('witness',point),('end',np.array(vals['q'])*1.e3)]:
                ds,dx,dy=(pos-p)@A
                coord.append(dict(board=tag,source=i,receiver=j,route=name,position=role,lab_x_um=pos[0],lab_y_um=pos[1],lab_z_um=pos[2],
                   in_source_x_um=dx,in_source_y_um=dy,in_source_long_um=ds))
    assert {(r['source'],r['receiver'])for r in out}>=set(TAGS[:2])
    cwrite('straight.csv',out);cwrite('coordinates.csv',coord)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',SCRIPTS/'spatial.py',BOARDS[tag],d/'samples.csv',d/'powers.npz',d/'task.json']))
    jwrite('checks.json',dict(board=tag,count=len(out),convention='receiver unit direction expressed in source frame, positive angle rotates source tangent toward source X. Gap receiver minus source. Arc lengths before and after are positive.',
             fields='complex (real, imaginary) in scalar order 0, X, Y at nearest station, h28w, no external material attenuation',absolute_valid=False))
if __name__=='__main__':run()
