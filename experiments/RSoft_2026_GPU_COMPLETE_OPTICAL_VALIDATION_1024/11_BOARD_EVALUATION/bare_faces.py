"""Four-face Wronskian over the intersection of two finite tilted straight-guide slabs."""
from board_base import *
from flux_fields import Full,MODE,table,SEM,norm
from angular_basis import leggauss
from bare_contrast import INPUT,OTHER,decode,power
import numpy as np
import time
CONFIG={'C':(6,54.,14.,12),'M':(9,76.,10.,16),'F':(12,96.,7.,18),'U':(16,116.,5.,18)}
BULK=JOB/'real_slab_F'
def job(k):
    return ('faces_'+k,'bare_faces.py',[k],['checks.json','balance.csv','modes.csv','boundaries.csv','operators.npz','sources.csv'],
      dict(lane='num',priority=18.12+.002*list(CONFIG).index(k),ram=425,group='board_faces',limit=1,
           deps=['board_real_slab_F','board_flux_field_probe']))
def xyquad(n,pad,h,shift,scale,limits):
    bound=np.unique(np.r_[0.,3.,3.5,4.,6.5,12.,18.,24.,32.,48.,64.,80.,96.,pad])
    bound=bound[bound<=pad];base=np.r_[-bound[:0:-1],bound]
    edges=np.unique(np.r_[base,shift+base*scale])
    lo=max(min(limits),edges.min());hi=min(max(limits),edges.max())
    if hi<=lo:return np.empty(0),np.empty(0)
    v=np.r_[lo,edges[(edges>lo+1.e-8)&(edges<hi-1.e-8)],hi]
    v=v[np.r_[True,np.diff(v)>1.e-8]]
    if len(v)<2:return np.empty(0),np.empty(0)
    # Resolve the intervening oscillatory interval as well as the two core interfaces.
    # For extremely large separation support, the tails are negligible on the scale tested.
    H=max(h,(hi-lo)/200.)
    v=np.concatenate([np.linspace(a,b,1+int(np.ceil((b-a)/H)))[:-1]for a,b in zip(v,v[1:])]+[np.array([v[-1]])])
    u,w=leggauss(n);mid=.5*(v[:-1]+v[1:]);step=.5*np.diff(v)
    return (mid[:,None]+step[:,None]*u).ravel(),(step[:,None]*w).ravel()
def face(full,p,source,back,k):
    n,pad,h,order=CONFIG[k];b=full.d['beta']
    angle=np.deg2rad(float(p['signed_receiver_in_source_deg']))
    st=np.sin(angle);ct=np.cos(angle);d=float(p['dy_um'])
    sa,sb,ra,rb=[float(p[q+'_straight_'+r+'_um'])for q in ('source','receiver')for r in ('before','after')]
    if source:
        z=-sa if back else sb
        # t = c z + s U in the variable source cross section.
        limits=sorted(((-ra-ct*z)/st,(rb-ct*z)/st))
        shift=(st*z/ct,d)
    else:
        z=-ra if back else rb
        # s = c z - s U in the variable receiver cross section.
        limits=sorted(((ct*z+sa)/st,(ct*z-sb)/st))
        shift=(-st*z/ct,-d)
    x,u=xyquad(n,pad,h,shift[0],1./ct,limits)
    y,v=xyquad(n,pad,h,shift[1],1.,(-np.inf,np.inf))
    mat=np.zeros((3,3),complex);grads=mat.copy()
    if len(x):
        batch=max(1,int(35000/len(x)))
        for q in range(0,len(y),batch):
            Y,X=np.meshgrid(y[q:q+batch],x,indexing='ij');X=X.ravel();Y=Y.ravel()
            area=np.outer(v[q:q+batch],u).ravel()
            if source:
                t=ct*z+st*X
                a,_=full(X,Y,order=order);r,g=full(ct*X-st*z,Y-d,b=(-st,0.),order=order)
                phase=np.exp(1j*b[:,None]*z);phase2=np.exp(-1j*b[:,None]*t)
                A=a*phase*area
                mat+=(r*phase2)@A.T;grads+=(g*phase2)@A.T
            else:
                s=ct*z-st*X
                a,g=full(ct*X+st*z,Y+d,b=(st,0.),order=order);r,_=full(X,Y,order=order)
                phase=np.exp(1j*b[:,None]*s);B=r*np.exp(-1j*b[:,None]*z)*area
                mat+=B@(a*phase).T;grads+=B@(g*phase).T
    num=(b[None,:]+ct*b[:,None])*mat+1j*grads if source else (ct*b[None,:]+b[:,None])*mat-1j*grads
    flux=num/(2.*np.sqrt(np.outer(b,b)))
    return flux,dict(position_um=z,clip_start_um=limits[0],clip_end_um=limits[1],other_center_um=shift[0],height_um=shift[1],
        integration_points=len(x)*len(y),numerical_support_intersects=bool(len(x)),pad_um=pad,order=n,
        flux_norm=norm(flux,2),separable_overlap_norm=norm(mat,2))
def run(k):
    d=table(MODE);F=Full(d);src=cread(INPUT/'bare_aligned.csv')
    data=table(BULK/'operators.npz');raw=[];modes=[];summary=[];arrays={};start=time.perf_counter()
    for p in src:
        s=int(p['source']);r=int(p['receiver']);code=f'u{s}_{r}'
        f=decode(p['incident_04']);R=decode(p['suffix_04'])
        anchor=dict(board='O2',source=s,receiver=r,grid=k,angle_deg=p['signed_receiver_in_source_deg'],dy_um=p['dy_um'])
        M={}
        for name,side in [('source',True),('receiver',False)]:
            for label,lo in [('begin',True),('end',False)]:
                A,info=face(F,p,side,lo,k);M[name+'_'+label]=A
                raw.append(dict(**anchor,surface=name,side=label,**info,post_pre_alpha_db=db(power(R@A@f)),absolute_valid=False))
        M['incoming']=M['source_begin']+M['receiver_begin']
        M['outgoing']=M['source_end']+M['receiver_end']
        M['bulk_source']=data[code+'_emitter_direct']
        M['bulk_receiver']=data[code+'_receiver_direct']
        M['adjusted_source']=M['bulk_source']+M['incoming']
        M['adjusted_receiver']=M['bulk_receiver']+M['outgoing']
        M['volume_difference']=M['bulk_source']-M['bulk_receiver']
        M['surface_difference']=M['outgoing']-M['incoming']
        M['residual']=M['volume_difference']-M['surface_difference']
        den=max(norm(M[name],2)for name in ('incoming','outgoing','bulk_source','bulk_receiver'))
        fref=max(norm(R@M[name]@f)for name in ('incoming','outgoing','bulk_source','bulk_receiver'))
        err=norm(M['residual'],2)/den;errf=norm(R@M['residual']@f)/fref
        row=dict(**anchor,flux_error=norm(M['residual'],2),relative_flux_error=err,relative_readout_error=errf,
             relative_unbalanced=norm(M['volume_difference'],2)/den,absolute_valid=False)
        for key,z in M.items():
            arrays[code+'_'+key]=z
            row[key+'_port_pre_alpha_db']=db(power(R@z@f));row[key+'_slab_db']=db(power(z@f))
        summary.append(row)
        for j in range(3):
            for i in range(3):
                scale=max(abs(M[key][j,i])for key in ('incoming','outgoing','bulk_source','bulk_receiver'))
                elem=dict(**anchor,in_mode='FXY'[i],out_mode='FXY'[j],residual_amplitude=abs(M['residual'][j,i]),
                    relative_error_amplitude=abs(M['residual'][j,i])/scale if scale else None,absolute_valid=False)
                for name,z in M.items():elem[name+'_db']=db(abs(z[j,i])**2)
                modes.append(elem)
        print(s,r,round(row['adjusted_source_port_pre_alpha_db'],6),round(row['adjusted_receiver_port_pre_alpha_db'],6),err,errf,
            round(time.perf_counter()-start,1),flush=True)
    cwrite('balance.csv',summary);cwrite('modes.csv',modes);cwrite('boundaries.csv',raw)
    np.savez_compressed('operators.npz',**arrays)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'board_base.py',HERE/'flux_fields.py',HERE/'angular_basis.py',MODE,
      SEM/'spectral.py',INPUT/'bare_aligned.csv',INPUT/'task.json',BULK/'operators.npz',BULK/'checks.json',BULK/'task.json']))
    jwrite('checks.json',dict(tier=k,pairs=len(summary),individual_faces=len(raw),quadrature_points=sum(r['integration_points']for r in raw),
       max_relative_flux_error=max(r['relative_flux_error']for r in summary),max_relative_readout_error=max(r['relative_readout_error']for r in summary),
       omitted_far_faces=sum(not r['numerical_support_intersects']for r in raw),
       identity='K_source - K_receiver = S(source end)+S(receiver end)-S(source begin)-S(receiver begin). The two slabs are intersected, not extended to infinity.',
       support='Each face clipped by the other slab and an explicit numerical transverse support. A disjoint numerical support does not imply an exact zero.',
       caution='Wronskian for isolated infinite straight fields. Adjusted overlaps include isolated tails at the cuts and are not transmitted crosstalk.',
       absolute_valid=False))
if __name__=='__main__':run(sys.argv[1])
