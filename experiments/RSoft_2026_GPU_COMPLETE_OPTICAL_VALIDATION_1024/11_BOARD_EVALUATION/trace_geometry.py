"""A connected tube around each qualifying common normal. Independent source and receiver arc charts."""
from board_base import *
from spatial import derive
from collections import Counter
import numpy as np
from numpy.linalg import norm
from signed_frame import T,dot
BASE=220.
def job(tag,probe=False):
    stem=('traj_geom2_'if probe else'traj_geom_')+tag
    return (stem,'trace_geometry.py',[tag,str(5. if probe else 16.)],
        ['checks.json','curve.npz','intervals.csv','sources.csv','knots.csv'],
        dict(lane='num',priority=19.22+.18*probe,ram=488,group='board_tubes',limit=1,
             deps=['board_sresp_'+tag]))
def unit_chart(tag,ids):
    routes=load(tag);data=[];names=[]
    for i in sorted(set(ids)):
        route=routes[i-1]
        assert route['route_id']==i
        for k in derive(route['parts'])['analytic']:
            data.append([i,k['i'],k['s0_mm']*1.e3,k['s1_mm']*1.e3,*np.multiply(k['p'],1.e3),*k['t'],*k['frame_x'],*k['frame_y'],
                 k['kx_mm_inv']*1.e-3,k['ky_mm_inv']*1.e-3])
            names.append(k['kind'])
    return np.array(data),np.array(names)
class Chart:
    stride=2.**19
    def __init__(self,pack):
        self.pack=pack
        self.ids=pack[:,0].astype(int);self.L=np.zeros(1025)
        self.ends=pack[:,3]+self.stride*self.ids
        assert min(np.diff(self.ends))>0
        np.maximum.at(self.L,self.ids,pack[:,3])
        assert max(self.L)<self.stride
        self.P=pack[:,4:7];self.t=pack[:,7:10]
        self.X=pack[:,10:13];self.Y=pack[:,13:16]
        self.k=norm(pack[:,16:],axis=1)
        self.ab=pack[:,16:]/np.maximum(self.k[:,None],1.e-20)
        self.n=self.ab[:,:1]*self.X+self.ab[:,1:]*self.Y
        self.kappa=self.k[:,None]*self.n
        self.joins={i:pack[self.ids==i,3][:-1]for i in np.unique(self.ids)}
    def state(self,ids,s,frame=False):
        assert len(s)>0 and np.min(s)>-1.e-6 and np.max(s-self.L[ids])<1.e-6
        s=np.clip(s,0.,self.L[ids])
        ix=np.searchsorted(self.ends,self.stride*ids+s)
        assert np.array_equal(self.ids[ix],ids)
        l=s-self.pack[ix,2];theta=l*self.k[ix]
        u=np.sin(theta)[:,None];w=(2.*np.sin(.5*theta)**2)[:,None]
        t=self.t[ix];n=self.n[ix];g=self.k[ix,None]
        p=self.P[ix]+(np.sinc(theta/np.pi)*l)[:,None]*t+w/np.maximum(g,1.e-20)*n
        T0=t*(1.-w)+u*n;v=-u*t-w*n
        curv=g*(n+v)
        if frame:
            x=self.X[ix]+self.ab[ix,:1]*v;y=self.Y[ix]+self.ab[ix,1:]*v
            return p,T0,curv,np.stack((x,y),axis=2),ix
        return p,T0,curv
    def project(self,src,dst,s,estimate,frame=False):
        A=self.state(src,s,frame);x=A[0]
        L=self.L[dst];t=np.clip(estimate,0.,L)
        for j in range(7):
            q,u,k=self.state(dst,t)
            resid=dot(x-q,u);a=1.-dot(x-q,k)
            step=resid/np.maximum(.25,a)
            nxt=np.clip(t+step,0.,L)
            tol=max(abs(nxt-t));t=nxt
            if tol<2.e-8:break
        B=self.state(dst,t,frame);r=x-B[0];resid=dot(r,B[1]);d=norm(r,axis=1)
        # Outward beyond the true plane of the input or output.
        outside=((t<=1.e-8)&(resid<0.))|((t>=L-1.e-8)&(resid>0.))
        return t,d,outside,resid,A,B
def walk(C,tag,fields,h):
    # The central exact coextensive piece is known at constant separation. Search only its two flanks.
    i=fields['source'];j=fields['receiver'];s0=fields['station_um'];t0=s0[fields['reverse_row0']]
    flat=fields['flat_overlap_um']*fields['exact_co']
    m=len(s0);rows=np.tile(np.arange(m),2);sign=np.repeat([-1.,1.],m)
    a0=s0[rows]+sign*flat[rows]*.5;b0=t0[rows]+sign*flat[rows]*.5
    x=i[rows];y=j[rows]
    assert np.min(a0)>-.0001 and np.max(a0-C.L[x])<.0001
    avail=np.maximum(0.,np.where(sign>0.,C.L[x]-a0,a0))
    begin=np.zeros(len(rows));end=np.zeros(len(rows));kind=np.zeros(len(rows),int)
    got=np.zeros(len(rows),bool)
    sample_count=0
    for z in range(int(np.ceil(max(avail)/(h*96.)))+2):
        t=np.flatnonzero(~got)
        if not len(t):break
        delta=np.arange(1,97,dtype=float)*h+h*96.*z
        r=np.repeat(t,len(delta))
        extent=np.tile(delta,len(t));loc=np.minimum(extent,avail[r])
        s=np.clip(a0[r]+sign[r]*loc,0.,C.L[x[r]])
        u,d,out,eps,A,B=C.project(x[r],y[r],s,b0[r]+sign[r]*loc)
        done=(d>=BASE)|out|(extent>=avail[r])
        done=done.reshape(len(t),-1);ok=done.any(axis=1);first=np.argmax(done,axis=1)
        use=np.where(ok,first+1,len(delta))
        keep=(np.arange(len(delta))[None,:]<use[:,None]).ravel()
        assert min(dot(A[1][keep],B[1][keep]))>.75
        assert np.max(abs(eps[keep&~out]),initial=0.)<1.e-4
        sample_count+=int(keep.sum())
        k=t[ok];last=first[ok];indices=np.flatnonzero(ok)*len(delta)+last
        end[k]=loc[indices];begin[k]=np.maximum(0.,delta[last]-h)
        kind[k]=np.where(d[indices]>=BASE,1,np.where(out[indices],2,3));got[k]=True
    assert got.all()and np.min(end-begin)>-1.e-5
    jj=np.flatnonzero(kind!=3)
    # Distances and endpoint crossings are monotone locally within each short bisection bracket.
    if len(jj):
        lo=begin[jj];hi=end[jj]
        for trial in range(29):
            mid=(lo+hi)*.5;s=np.clip(a0[jj]+sign[jj]*mid,0.,C.L[x[jj]])
            p,d,out,*_=C.project(x[jj],y[jj],s,b0[jj]+sign[jj]*mid)
            stop=(d>=BASE)|out
            lo=np.where(stop,lo,mid);hi=np.where(stop,mid,hi)
        end[jj]=lo
    s=np.clip(a0+sign*end,0.,C.L[x])
    u,d,out,eps,A,B=C.project(x,y,s,b0+sign*end)
    assert max(abs(eps))<.002 and max(d)<BASE+.001
    assert min(dot(A[1],B[1]))>.75
    reset=(kind!=3)&(abs(d-BASE)>.001)
    assert np.all(np.minimum(u[reset],C.L[y[reset]]-u[reset])<.001)
    kind[reset]=2
    kind[(kind!=3)&(abs(d-BASE)<=.001)]=1
    # Arc coordinate is always the source coordinate of this directed row.
    B0=np.column_stack((s,u,d,eps,dot(A[1],B[1]),kind))
    bounds=np.stack([B0[:m],B0[m:]],axis=1)
    assert np.all(bounds[:,0,0]<bounds[:,1,0]) and np.all(bounds[:,0,1]<bounds[:,1,1])
    return bounds,sample_count
def build_cut(C,q,bounds):
    # Include all bends in the source chart and all receiver bends mapped by their normal planes.
    i=q['source'];j=q['receiver'];s=q['station_um'];t=s[q['reverse_row0']]
    points=[];spec=[]
    for l,(a,b)in enumerate(zip(i,j)):
        lo,hi=bounds[l,:,0];r0,r1=bounds[l,:,1]
        knots=C.joins[a];width=.5*q['flat_overlap_um'][l]*q['exact_co'][l]
        p=[lo,hi,s[l],s[l]-width,s[l]+width,*knots[(knots>lo)&(knots<hi)]]
        points.append(p)
        cuts=C.joins[b]
        spec.extend((l,u)for u in cuts[(cuts>r0+.0001)&(cuts<r1-.0001)])
    if spec:
        r=np.array([a for a,b in spec]);v=np.array([b for a,b in spec])
        P,T0,_=C.state(j[r],v);lo,hi=bounds[r,0,0],bounds[r,1,0]
        z=lo+(hi-lo)*(v-bounds[r,0,1])/(bounds[r,1,1]-bounds[r,0,1])
        for k in range(8):
            A,B,_=C.state(i[r],z)
            rate=dot(B,T0);assert np.all(rate>.75)
            err=dot(A-P,T0)
            z=np.clip(z-err/rate,lo,hi)
            if np.max(abs(err))<1.e-7:break
        assert max(abs(dot(C.state(i[r],z)[0]-P,T0)))<.0001
        for a,u in zip(r,z):points[a].append(u)
    knots=[];ranges=[]
    for l,p in enumerate(points):
        lo,hi=bounds[l,:,0]
        v=np.sort(np.clip(p,lo,hi))
        v=v[np.r_[True,np.diff(v)>1.e-6]];v[-1]=hi
        assert min(np.diff(v))>1.e-7
        for a,b in zip(v[:-1],v[1:]):
            center=abs(.5*(a+b)-s[l])<(.5*q['flat_overlap_um'][l]-1.e-6)and q['exact_co'][l]
            knots.append((l,a,b,int(center)))
        ranges.append(len(v)-1)
    return np.array(knots),ranges
def run(tag,h):
    d=JOB/('orient_'+tag)
    with np.load(d/'samples.npz',allow_pickle=False)as f:
        keep=np.flatnonzero(f['strict']);where=np.full(len(f['strict']),-1,dtype=int);where[keep]=np.arange(len(keep))
        q={k:f[k][keep]for k in ('source','receiver','anchor_index0','gap_um','station_um','reverse_row0','flat_overlap_um','exact_co','angle_deg','max_axial_um')}
    q['reverse_row0']=where[q['reverse_row0']];q['broad_row0']=keep
    reverse=q['reverse_row0'];assert np.all(reverse>=0)and np.array_equal(reverse[reverse],np.arange(len(keep)))
    pack,names=unit_chart(tag,q['source']);C=Chart(pack)
    t,dist,out,resid,A,B=C.project(q['source'],q['receiver'],q['station_um'],q['station_um'][reverse])
    assert max(abs(t-q['station_um'][reverse]))<.002 and max(abs(dist-q['gap_um']))<.0001
    bounds,samples=walk(C,tag,q,h)
    knots,counts=build_cut(C,q,bounds)
    rows=[];intervals=[]
    for x,a,b,flat in knots:
        k=int(x);rows.append(dict(board=tag,source=q['source'][k],receiver=q['receiver'][k],trace_row0=k,
             initial_um=a,final_um=b,exact_co_middle=bool(flat)))
    stop=['','gap_220','receiver_terminal','source_terminal']
    for l,(a,b)in enumerate(zip(q['source'],q['receiver'])):
        x,y=bounds[l]
        intervals.append(dict(board=tag,source=a,receiver=b,trace_row0=l,broad_row0=keep[l],gap_um=q['gap_um'][l],
          angle_deg=q['angle_deg'][l],source_center_um=q['station_um'][l],receiver_center_um=q['station_um'][reverse[l]],
          source_begin_um=x[0],source_end_um=y[0],receiver_begin_um=x[1],receiver_end_um=y[1],source_span_um=y[0]-x[0],
          receiver_span_um=y[1]-x[1],begin_gap_um=x[2],end_gap_um=y[2],start_type=stop[int(x[-1])],stop_type=stop[int(y[-1])],
          start_cos=x[4],stop_cos=y[4],intervals=counts[l],flat_center_um=q['flat_overlap_um'][l]*q['exact_co'][l],
          axial_offset_um=q['max_axial_um'][l],absolute_valid=False))
    cwrite('intervals.csv',intervals);cwrite('knots.csv',rows)
    np.savez_compressed('curve.npz',**q,packed=pack,packed_names=names,bounds=bounds,knots=knots)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'signed_frame.py',SCRIPTS/'spatial.py',BOARDS[tag],
        d/'samples.npz',d/'checks.json',d/'task.json']))
    jwrite('checks.json',dict(board=tag,directed=len(keep),overshoot_step_um=h,coarse_points=samples,
        source_span_um=sum(v['source_span_um']for v in intervals),n_edges=len(rows),
        endpoint_types=Counter(v[k]for k in ('start_type','stop_type')for v in intervals),
        widest_angle_edge_deg=float(np.rad2deg(np.arccos(min(bounds[:,:,4].ravel())))),
        axial_anchor_um=max(q['max_axial_um']),max_shift_to_exact_projection_um=max(abs(t-q['station_um'][reverse])),
        stop='first sampled 220 um radial crossing or either launch/receive plane. Side lengths then refined to event root.',
        connected_at_resolution=True,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]))
