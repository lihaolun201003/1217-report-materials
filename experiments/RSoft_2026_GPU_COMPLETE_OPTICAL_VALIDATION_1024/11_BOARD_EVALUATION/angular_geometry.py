"""Isolate connected true 3D neighbourhoods, with transported continuous frames."""
from board_base import *
from sections import clip
from history_xt import table,cp,mag
from states import Engine
from scipy.optimize import brentq
import numpy as np
from collections import defaultdict
TARGET=JOB/'targets'
FRAME=JOB/'angular_geometry'
def dot(a,b):return np.sum(a*b,axis=-1)
def col(a):return a[:,None]
def vec(x):return np.array(x,dtype=float)
class Piece:
    def __init__(self,p):
        self.i=int(p['i']);self.s0=p['s0_mm']*1.e3;self.s1=p['s1_mm']*1.e3
        self.p=vec(p['p'])*1.e3;self.t=vec(p['t'])
        self.x=vec(p['frame_x']);self.y=vec(p['frame_y'])
        self.kx=p['kx_mm_inv']*1.e-3;self.ky=p['ky_mm_inv']*1.e-3
        self.k=math.hypot(self.kx,self.ky)
        if self.k:
            self.r=1./self.k;self.a=self.kx/self.k;self.b=self.ky/self.k
            self.n=self.a*self.x+self.b*self.y
            assert np.linalg.norm(self.p+self.n*self.r-vec(p['center'])*1.e3)<1.e-4
        assert np.linalg.norm(np.cross(self.x,self.y)-self.t)<1e-8
        stop=self.at(vec([self.s1]))
        assert np.linalg.norm(stop[0][0]-vec(p['q'])*1.e3)<1.e-4
        assert np.linalg.norm(stop[3][0]-vec(p['v']))<1.e-8
    def at(self,s):
        l=s-self.s0
        if not self.k:
            return self.p+col(l)*self.t,*[np.broadcast_to(v,(len(l),3)) for v in (self.x,self.y,self.t)]
        a=l*self.k;u=np.sin(a);w=2*np.sin(.5*a)**2
        p=self.p+self.r*(col(u)*self.t+col(w)*self.n)
        t=col(1.-w)*self.t+col(u)*self.n
        delta=-col(u)*self.t-col(w)*self.n
        x=self.x+self.a*delta;y=self.y+self.b*delta
        return p,x,y,t
    def coord(self,p):
        q=p-self.p
        a=dot(q,self.t)
        if self.k:a=self.r*np.arctan2(a,self.r-dot(q,self.n))
        return self.s0+a
class Curve:
    def __init__(self,route,ids):
        self.route_id=route['id'];self.sha=route['route_sha256']
        self.blocks=[Piece(route['analytic'][k]) for k in ids]
        self.start=self.blocks[0].s0;self.end=self.blocks[-1].s1
        self.cuts=np.array([p.s1 for p in self.blocks[:-1]])
        for a,b in zip(self.blocks,self.blocks[1:]):
            assert abs(a.s1-b.s0)<1e-6
            av=a.at(vec([a.s1]));bv=b.at(vec([b.s0]))
            assert max(np.linalg.norm(u-v) for u,v in zip(av,bv))<1.e-4
    def at(self,s):
        assert s.min()>self.start-.001 and s.max()<self.end+.001
        if len(self.blocks)==1:
            block=self.blocks[0]
            return (*block.at(s),np.full(len(s),block.kx),np.full(len(s),block.ky))
        idx=np.searchsorted(self.cuts,s)
        arr=[np.empty((len(s),3)) for _ in range(4)]+[np.empty(len(s)),np.empty(len(s))]
        for k,b in enumerate(self.blocks):
            ok=idx==k
            if not ok.any():continue
            vals=(*b.at(s[ok]),b.kx,b.ky)
            for X,V in zip(arr,vals):X[ok]=V
        return tuple(arr)
    def nearest(self,points):
        # Within the local tube each piece is shorter than a semicircle.
        # A shared cut has a common normal plane because the tangent is continuous.
        if len(self.blocks)==1:b=self.blocks[0];s=b.coord(points)
        else:
            choices=np.stack([z.coord(points) for z in self.blocks])
            lengths=np.array([[z.s1] for z in self.blocks[:-1]])
            index=np.sum(choices[:-1]>lengths,axis=0)
            s=choices[index,np.arange(len(points))]
        return s
    def project(self,points,allow_outside=False):
        s=self.nearest(points)
        if allow_outside:s=np.clip(s,self.start,self.end)
        p,x,y,t,*_=self.at(s)
        delta=points-p
        if not allow_outside:
            tol=max(abs(dot(delta,t)))
            assert tol<1.e-4,(tol,self.route_id)
        return s,dot(delta,x),dot(delta,y),np.linalg.norm(delta,axis=1),t
def groups():
    # Two distinct planar-arc contacts of 396 and 393 are kept separate.
    rows=cread(TARGET/'contact_spans.csv')
    for r in cread(TARGET/'directed_14.csv'):
        if r['sense']!='angled':continue
        key=(r['board'],r['source'],r['receiver'])
        family=defaultdict(list)
        for w in rows:
            if tuple(w[k] for k in ('board','source','receiver'))!=key:continue
            label=w['piece_i'] if key[1]=='396' else 'single'
            family[label].append(w)
        for idx,v in enumerate(family.values()):
            y=min(v,key=lambda z:float(z['gap_um']))
            sid='_'.join(key)+f'_{idx}'
            ids=lambda c:sorted(set(int(t[c]) for t in v))
            yield dict(site=sid,board=key[0],source=int(key[1]),receiver=int(key[2]),priority_site=idx==0,
                source_s_um=1.e3*float(y['source_s0_mm']),receiver_s_um=1.e3*float(y['receiver_s_at_source0_mm']),
                src_ids=ids('piece_i'),rx_ids=ids('piece_j'),nearest_um=float(y['gap_um']),
                angle_deg=float(y['angle_deg']),src_sha=r['source_hash'],rx_sha=r['receiver_hash'])
def region(src,dst,s0,t0,edge=220.):
    points=np.linspace(dst.start,dst.end,int(np.ceil((dst.end-dst.start)/15))+1)
    v,*_=dst.at(points)
    _,_,_,d,_=src.project(v,True)
    idx=np.flatnonzero(d<edge)
    assert len(idx) and idx[0]>0 and idx[-1]<len(points)-1 and np.max(np.diff(idx))==1,(src.route_id,d.min(),d[0],d[-1],edge)
    def f(t):
        a=dst.at(vec([t]))[0]
        return src.project(a,True)[3][0]-edge
    lo=brentq(f,points[idx[0]-1],points[idx[0]])
    hi=brentq(f,points[idx[-1]],points[idx[-1]+1])
    assert lo<t0<hi
    knots=[lo,t0,hi]
    knots.extend(x for x in dst.cuts if lo<x<hi)
    for x in src.cuts:
        def split(t):
            p=dst.at(vec([t]))[0]
            return src.nearest(p)[0]-x
        if split(lo)*split(hi)<0:
            u=brentq(split,lo,hi)
            knots.extend(x for x in (u-2,u-.05,u,u+.05,u+2) if lo<x<hi)
    vals=np.linspace(lo,hi,1001);coords=dst.at(vals)[0]
    stations=src.nearest(coords)
    assert min(stations)>src.start+5. and max(stations)<src.end-5.
    return sorted(set(float(x) for x in knots))
def loadsite(item,allroutes):
    w=allroutes[item['board']]
    f=w[str(item['source'])];g=w[str(item['receiver'])]
    assert f['route_sha256']==item['src_sha'] and g['route_sha256']==item['rx_sha']
    return Curve(f,item['src_ids']),Curve(g,item['rx_ids'])
def geometry():
    data=jread(TARGET/'routes_analytic.json')
    events=list(groups());assert len(events)==6
    rows=[];profiles={};tasks=set()
    for e in events:
        f,g=loadsite(e,data);i=e['source_s_um'];j=e['receiver_s_um']
        a,x,y,t,*_=f.at(vec([i]));b,u,v,z,*_=g.at(vec([j]))
        assert abs(np.linalg.norm(a-b)-e['nearest_um'])<1.e-4
        assert abs(np.degrees(np.arccos(np.clip(dot(t,z),-1,1)))[0]-e['angle_deg'])<1.e-6
        e['delta_x_um']=float(dot(b-a,x)[0]);e['delta_y_um']=float(dot(b-a,y)[0])
        for which,c,d,s0,t0 in [('receiver',f,g,i,j),('source',g,f,j,i)]:
            knots=region(c,d,s0,t0)
            lo,hi=knots[0],knots[-1]
            e[which+'_cuts_um']=knots
            step=max(.5,(hi-lo)/1300.)
            S=np.linspace(lo,hi,int(np.ceil((hi-lo)/step))+1)
            p,X,Y,T,*_=d.at(S)
            z,dx,dy,gap,U=c.project(p)
            angle=np.degrees(np.arccos(np.clip(dot(U,T),-1.,1.)))
            for m in range(len(S)):
                rows.append(dict(site=e['site'],integration_axis=which,s_um=S[m],s_relative_um=S[m]-t0,other_station_um=z[m],
                    dx_projected_um=dx[m],dy_projected_um=dy[m],center_distance_um=gap[m],angle_deg=angle[m],
                    x_mm=p[m,0]*.001,y_mm=p[m,1]*.001,z_mm=p[m,2]*.001))
        print(e['site'],e['angle_deg'],e['receiver_cuts_um'],e['source_cuts_um'],flush=True)
        r=data[e['board']][str(e['source'])]
        h=data[e['board']][str(e['receiver'])]
        si=i*.001;sj=j*.001
        head=[[100.,0.,0.]]+clip(r,0.,si)
        tail=clip(h,sj,h['stats']['length_mm'])+[[100.,0.,0.]]
        back=[[L,-kx,ky] for L,kx,ky in reversed(clip(h,0.,sj))]+[[100.,0.,0.]]
        for label,seq in [('head',head),('tail',tail),('back',back)]:
            p=uid(seq)
            profiles[p]=seq;e[label]=p;tasks.add(('P' if label=='head' else 'S',p))
        e['path_out_mm']=si+h['stats']['length_mm']-sj
        e['path_back_mm']=si+sj
    return events,rows,profiles,tasks
def run():
    files=[Path(__file__),HERE/'board_base.py',HERE/'sections.py',HERE/'states.py',
              TARGET/'routes_analytic.json',TARGET/'directed_14.csv',TARGET/'contact_spans.csv']
    events,rows,prof,tasks=geometry()
    cwrite('events.csv',events);cwrite('paths.csv',rows);jwrite('sites.json',events);jwrite('profiles.json',prof)
    fields={};audit=[];operators=[]
    for n in (24,28,32):
        statepath=JOB/f'states{n}/states.npz';files.append(statepath)
        saved=table(statepath)
        engine=Engine(n)
        out,nodes=engine.execute(prof,tasks)
        operators.extend(engine.log.values())
        for k,lvl in enumerate(saved['levels']):
            fields[f'{lvl}_b']=engine.beta[k];fields[f'{lvl}_carrier']=np.array(engine.z.B)
            for e in events:
                pre=out['P',e['head']][k];coeff=engine.z.modes@pre
                forward=out['S',e['tail']][k]
                back=out['S',e['back']][k]
                delay=None;error=None
                if e['priority_site']:
                    index=np.flatnonzero(saved['prefix_keys']==e['head'])[0]
                    alt=np.flatnonzero(saved['suffix_keys']==e['tail'])[0]
                    error=np.linalg.norm(saved['incident'][index,k]-coeff)
                    delay=np.linalg.norm(saved['post_transfer'][alt,k]-forward)
                    assert max(error,delay)<1.e-7
                key=f"{e['site']}_{lvl}"
                fields[key+'_f']=coeff;fields[key+'_forward']=forward;fields[key+'_back']=back
                audit.append(dict(site=e['site'],level=lvl,power0=abs(coeff[0])**2,powerX=abs(coeff[1])**2,powerY=abs(coeff[2])**2,
                     odd_fraction=mag(coeff[1:])/mag(coeff),guided_power=mag(coeff),window_power=mag(pre),
                     receiver_norm=np.linalg.norm(forward,2),reverse_norm=np.linalg.norm(back,2),
                     previous_source_error=error,previous_tail_error=delay))
    cwrite('launch.csv',audit);cwrite('operators.csv',operators)
    np.savez_compressed('history.npz',**fields)
    cwrite('sources.csv',manifest(files));jwrite('checks.json',dict(directed_targets=5,isolated_sites=6,support_um=220,
       levels=6,launch_states=len(audit),max_reference_source_error=max(r['previous_source_error'] or 0 for r in audit),
       max_reference_tail_error=max(r['previous_tail_error'] or 0 for r in audit),
       validity='scalar frozen launch and tail at closest stations; no proof of vector coupling or radiation scattering'))
if __name__=='__main__':run()
