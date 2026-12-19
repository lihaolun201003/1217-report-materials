"""Continuous complex scalar launch and receiver for co-propagating and selected control sites.

Both longitudinal laws are applied to the same transverse Galerkin eigenbasis.
Only exact sequence prefixes are reused. No projection at internal bends or joins.
"""
from board_base import *
import numpy as np
import sem
from sem_forward import CONFIGS,root
from sem_check import encode
import time,collections,gc
from dataclasses import asdict
import scipy
from scipy import linalg
LITERAL='sections'

class Engine:
    def __init__(self,n):
        self.n=n
        self.A=CONFIGS[f's{n}w'];self.B=CONFIGS[f'h{n}w']
        assert self.A.slug()==self.B.slug()
        self.z=z=sem.Solver(self.A,cache=False)
        self._operator=z.operator
        self.old=RAWOLD/'spectral/factors'/self.A.slug()
        self.log={};self.max_gain=0.;self.max_batch_difference=0.
        self.rounding=0.
        z.operator=self._verified
        self.beta=np.stack([z.beta,root(z.beta,z.B)])
        assert self.beta.shape==(2,3)
        x,y=np.meshgrid(z.x,z.x)
        for k,p in enumerate([x,y],1):
            u=z.U@z.modes[k].reshape(n,n)@z.U.T*np.sqrt(np.outer(z.weights,z.weights))
            assert (p*u).sum()>0
        self._reference_done=set()
    def _verified(self,kx,ky,full=False):
        key=(kx,ky);z=self.z
        path=self.old/(uid(key)[:24]+'.npz')
        if full:return self._operator(kx,ky,True)
        old=path.is_file()
        if old:
            with np.load(path,allow_pickle=False) as t:
                assert tuple(t['k'])==key
                op=w,V,W=(t['w'],t['V'],t['inv'])
                rec=json.loads(str(t['info']))
        else:
            op,rec=self._operator(kx,ky,False)
            w,V,W=op
        assert rec['kx']==kx and rec['ky']==ky
        assert rec['eval_residual']<1e-8 and rec['inv_residual']<1e-7 and min(w.imag)>-2e-12
        if key not in self.log:
            # Validate each recovered matrix action against the current material and basis.
            ix=np.unique([0,len(w)//3,len(w)//2,len(w)-1,int(np.argmax(w.real))])
            H=z.hamiltonian(kx,ky)
            delta=float(np.max(abs(H@V[:,ix]-V[:,ix]*w[ix])))
            err=float(np.max(abs(W@V[:,ix]-np.eye(len(w))[:,ix])))
            assert delta<1e-8 and err<1e-7,(key,delta,err)
            self.log[key]=dict(level=self.n,kx=kx,ky=ky,reused=old,
              file=source_name(path) if old else '',sha256=sha(path) if old else '',
              check_eigen=delta,check_inverse=err,reported_eigen=rec['eval_residual'],reported_inverse=rec['inv_residual'],
              cond1=rec['cond1'],raw_min_imag=float(min(w.imag)))
        return op,rec
    def execute(self,profiles,tasks):
        z=self.z
        # Directed acyclic graph of exact prefixes. Parent index is part of the key.
        table={};by_depth=collections.defaultdict(lambda:collections.defaultdict(list))
        end=collections.defaultdict(list)
        for kind,key in sorted(tasks):
            parent=0 if kind=='P' else 1
            for h,(L,x,y) in enumerate(profiles[key],start=1):
                q=(parent,L,x,y)
                if q not in table:
                    kid=len(table)+2
                    table[q]=kid
                    k,_=z.transform(x,y)
                    by_depth[h][k].append((kid,*q))
                parent=table[q]
            end[parent].append((kind,key))
        parentset={r[0] for r in table}
        bases={0:z.start[:,None],1:z.modes.T.astype(np.complex128)}
        layer={k:np.column_stack((v,v)) for k,v in bases.items()}
        out={};start=time.perf_counter()
        for h,groups in sorted(by_depth.items()):
            nxt={}
            for k,batch in sorted(groups.items()):
                w,V,W=z.get(k)
                wh=root(w,z.B)
                for time0 in range(0,len(batch),8):
                    jobs=batch[time0:time0+8]
                    X=[];cols=[];length=[];begin=0
                    for kid,p,L,x,y in jobs:
                        key,(a,b)=z.transform(x,y)
                        assert key==k and L>0
                        self.rounding=max(self.rounding,L*max(abs(k[0]-max(abs(x),abs(y))),abs(k[1]-min(abs(x),abs(y)))))
                        q=layer[p];count=q.shape[1]
                        assert count in (2,6)
                        X.append(q[a])
                        length.extend([L]*(count//2));length.extend([-L]*(count//2))
                        cols.append((kid,p,L,x,y,b,slice(begin,begin+count)))
                        begin+=count
                    X=np.concatenate(X,axis=1)
                    ll=np.array(length)
                    phase=np.exp(1j*np.abs(ll)*np.where(ll>0,w[:,None],wh[:,None]))
                    H=V@(phase*(W@X))
                    self.max_gain=max(self.max_gain,float(np.max(np.sum(abs(H)**2,axis=0)-np.sum(abs(X)**2,axis=0))))
                    assert self.max_gain<1e-7,(self.max_gain,k)
                    for kid,p,L,x,y,b,sl in cols:
                        value=H[b,sl].copy()
                        marker=0 if k[0]==0 else 1 if k[1]==0 else 2
                        if marker not in self._reference_done:
                            ref=z.apply(L,x,y,layer[p][:,0])[0]
                            self.max_batch_difference=max(self.max_batch_difference,float(np.linalg.norm(ref-value[:,0])))
                            assert self.max_batch_difference<1e-8
                            self._reference_done.add(marker)
                        if kid in parentset:nxt[kid]=value
                        if kid not in end:continue
                        for kind,key in end[kid]:
                            if kind=='P':
                                assert value.shape[1]==2
                                out[kind,key]=value.T.copy()
                            else:
                                v=np.stack((z.modes@value[:,:3],z.modes@value[:,3:]))
                                assert max(np.linalg.norm(a,ord=2) for a in v)<1.00001
                                out[kind,key]=v
            layer=nxt
            print('depth',h,'ops',len(groups),'loaded',len(self.log),'saved',len(out),'of',len(tasks),'live',len(layer),
                'elapsed',round(time.perf_counter()-start,1),flush=True)
        assert set(out)==tasks
        return out,len(table)

def packed(c):
    return [[float(v.real),float(v.imag)] for v in c]
def run(dim,mode):
    rootdir=JOB/LITERAL
    files=[rootdir/'events.csv',rootdir/'outside_domain.csv',rootdir/'profiles.json',Path(__file__),HERE/'board_base.py',
        SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',SCRIPTS/'sem_check.py',SCRIPTS/'field.py']
    entries=cread(rootdir/'events.csv')+cread(rootdir/'outside_domain.csv')
    if mode=='targets':
        entries=[r for r in entries if r['priority_pair']=='True']
        assert len(entries)==14
    profiles=jread(rootdir/'profiles.json')
    assert all(uid(x)==k for k,x in profiles.items())
    pref=sorted(set(r['prefix_key'] for r in entries));suff=sorted(set(r['suffix_key'] for r in entries))
    tasks={('P',k) for k in pref}|{('S',k) for k in suff}
    e=Engine(dim);z=e.z
    vec,nodes=e.execute(profiles,tasks)
    pre=np.stack([vec['P',k] for k in pref])
    post=np.stack([vec['S',k] for k in suff])
    assert np.all(np.isfinite(pre)) and np.all(np.isfinite(post))
    coef=pre@z.modes.T
    power=np.sum(abs(coef)**2,axis=2)
    total=np.sum(abs(pre)**2,axis=2)
    assert np.max(power-total)<1e-9 and total.max()<1.00001
    assert power.min()>0
    np.savez_compressed('states.npz',levels=np.array([f's{dim}w',f'h{dim}w']),beta_envelope_um_inv=e.beta,
        carrier_um_inv=z.B,x_um=z.x,weights_um=z.weights,U=z.U,mode_vectors=z.modes,
        prefix_keys=np.array(pref),suffix_keys=np.array(suff),input_state=pre,
        incident=coef,post_transfer=post,lead_um=z.c.lead)
    items=[];checks=[]
    for k,level in enumerate([f's{dim}w',f'h{dim}w']):
        ref={}
        for tag in ('Z1778','Z2177'):
            f=OLDXT/f'modal/incident/{tag}_{level}_events.csv'
            if f.exists():
                files.append(f)
                for row in cread(f):ref[tag,int(row['source']),int(row['victim']),round(float(row['entry_mm']),6)]=row
        for row in entries:
            i=pref.index(row['prefix_key']);j=suff.index(row['suffix_key'])
            a=coef[i,k];p=abs(a)**2
            item={t:row[t] for t in ('board','event','source','receiver','sense','priority_pair','compatible','source_entry_mm','receiver_entry_mm','length_um','gap_um','dx_um','dy_um')}
            item.update(level=level,polarization='scalar',input_index=i,post_index=j,p0=p[0],pX=p[1],pY=p[2],
              guided=power[i,k],window=total[i,k],odd_fraction=(p[1]+p[2])/p.sum(),f=packed(a),
              x_minus_y_phase_rad=float(np.angle(a[1]*np.conj(a[2]))) if min(p[1],p[2])>1e-20 else None,
              prefix_key=row['prefix_key'],suffix_key=row['suffix_key'])
            items.append(item)
            rk=row['board'],int(row['source']),int(row['receiver']),round(float(row['source_entry_mm']),6)
            if rk not in ref:continue
            old=ref[rk]
            f0=np.array(json.loads(old['entrance_coefficients']))@np.array([1.,1j])
            t0=np.array(json.loads(old['post_coupling']))@np.array([1.,1j])
            z0=np.array(json.loads(old['exit']))@np.array([1.,1j])
            error_pre=float(np.linalg.norm(f0-a));error_post=float(np.linalg.norm(post[j,k]@t0-z0)/np.linalg.norm(t0))
            checks.append(dict(level=level,board=rk[0],source=rk[1],receiver=rk[2],
               abs_incident_error=error_pre,post_over_input_error=error_post))
    if mode=='all' and dim==28:
        assert len(checks)==2*(212+186),len(checks)
    if checks:assert max(max(t['abs_incident_error'],t['post_over_input_error']) for t in checks)<1e-7
    cwrite('incident.csv',items);cwrite('operators.csv',list(e.log.values()));cwrite('sources.csv',manifest(files))
    if checks:cwrite('legacy_crosscheck.csv',checks)
    jwrite('qualification.json',dict(dim=dim,mode=mode,events=len(entries),unique_head=len(pref),unique_tail=len(suff),dag_nodes=nodes,
        operator_keys=len(e.log),historical_operators=sum(r['reused'] for r in e.log.values()),
        max_step_gain=e.max_gain,max_batch_error=e.max_batch_difference,max_step_rounding_rad=e.rounding,
        n_legacy_checked=len(checks),max_pre_error=max((r['abs_incident_error'] for r in checks),default=None),
        max_post_error=max((r['post_over_input_error'] for r in checks),default=None),
        transverse=asdict(e.A),s_hash=encode(e.A),h_hash=encode(e.B),numpy=np.__version__,scipy=scipy.__version__,
        model='scalar forward complex history including radiation basis; no inter-guide interaction in prefixes or suffixes',
        absolute_power_valid=False))
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2])
