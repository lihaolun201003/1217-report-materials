"""Conditional, fixed-station orientation experiments, evaluated against the same radial screen and actual histories."""
from board_base import *
from signed_basis import Lookup,RAD,DB0
from signed_frame import sel,T
from collections import defaultdict
import numpy as np
from numpy.linalg import norm
REF=JOB/'structure_v1/real_structure_corrections.csv'
DIMS=(28,24)
MODEL=('scalar_1pct','scalar_frozen_launch','oriented_local','scalar_best_readout','signed_3mode','signed_port0','source_view','receiver_view',
       'independent_modes','Y_phase_cancel','Y_phase_align','frozen_no_propagation')
BASE='signed_3mode'
FIELDS=['source','receiver','station_um','gap_um','launch','own_tail','path_mm','frozen_launch_power','frozen_launch_plus_tail','fixed_one_percent_near','reverse_index0']
def job(tag):
    return ('sresp_'+tag,'signed_response.py',[tag],
      ['powers.npz','samples.csv','summary.csv','stations.csv','anchors.csv','checks.json','sources.csv'],
      dict(lane='num',priority=19.1,group='board_signed',limit=1,ram=510,deps=['board_orient_'+tag]))
def getpaths(tag):
    return JOB/f'orient_{tag}',JOB/f'sem_press_{tag}/stress.npz'
def take(tag):
    d,pressure=getpaths(tag)
    with np.load(d/'samples.npz',allow_pickle=False)as z:q={k:z[k]for k in z.files}
    i=q['source']-1;j=q['receiver']-1
    with np.load(pressure,allow_pickle=False)as z:
        assert np.all(z['stress_mask'][i,j])
        val=np.stack([z[k][i,j]for k in ('fund_upper','odd_upper')],axis=-1)
    return q,np.sqrt(val),cread(d/'anchors.csv')
def read(tag,level,q):
    idx=q['station_row0'];rev=q['reverse_row0']
    with np.load(sel(tag,level),allow_pickle=False)as f:rows={k:f[k][idx]for k in FIELDS}
    assert np.array_equal(rows['reverse_index0'],idx[rev])
    for k in ('source','receiver','station_um','gap_um'):assert np.array_equal(rows[k],q[k])
    return rows
def variant(q):
    yield 'broad',np.ones(len(q['source']),bool)
    yield 'strict',q['strict']
    yield 'co_nearest',q['exact_co']
    yield 'skew_nearest',q['strict']&~q['exact_co']
    for a in (.1,.5,1,2,3):yield f'up_to_{a}deg',q['strict']&(q['angle_deg']<=a+1.e-8)
def energy(x):return np.sum(abs(x)**2,axis=-1)
def apply(A,x):return np.einsum('nij,nj->ni',A,x)
def apply_one(q,h,root):
    i=q['source']-1;j=q['receiver']-1
    f=h['launch'];R=h['own_tail'][q['reverse_row0']]
    a=10**(-.005*h['path_mm']/20)
    F,O=root.T
    M=np.zeros_like(R);M[:,0,0]=q['k0_ratio']*F
    M[:,1:,1:]=q['odd_ratio']*O[:,None,None]
    section=1j*apply(M,f)
    output=1j*(R@M)*a[:,None,None]*f[:,None,:]
    full=output.sum(axis=2)
    assert max(norm(apply(R,section)*a[:,None]-full,axis=1))<1.e-13
    v,w=output[:,:,:2].sum(axis=2),output[:,:,2]
    center=energy(v)+energy(w);swing=2.*abs((v.conj()*w).sum(axis=-1))
    def other_side(label):
        B=M.copy();B[:,1:,1:]=q[label]*O[:,None,None]
        return energy(apply(R,apply(B,f)))*a*a
    values={'scalar_1pct':h['fixed_one_percent_near'],'scalar_frozen_launch':h['frozen_launch_power'],
        'oriented_local':energy(section),'scalar_best_readout':h['frozen_launch_plus_tail'],
        'signed_3mode':energy(full),'signed_port0':abs(full[:,0])**2,'source_view':other_side('odd_left'),
        'receiver_view':other_side('odd_right'),'independent_modes':np.sum(abs(output)**2,axis=(1,2)),
        'Y_phase_cancel':center-swing,'Y_phase_align':center+swing,'frozen_no_propagation':energy(full)/(a*a)}
    assert tuple(values)==MODEL
    for k,p in values.items():
        assert np.all(np.isfinite(p))and np.all(p>0.),(k,p.min(),p.max())
    assert np.min((center+swing)/values[BASE])>=1.-1.e-9 and np.max((center-swing)/values[BASE])<=1.+1.e-9
    assert np.max(values['oriented_local']/values['scalar_frozen_launch'])<1.001
    return values,section,output
def sine(k,L):
    s,v=np.linalg.eigh(k)
    return (v*np.sin(s*L))@v.T
def anchors(tag,q,refs,table,h,level):
    out=[];lut=Lookup();rev=q['reverse_row0']
    e=lut.env(q['gap_um'])
    for r in refs:
        idx=int(r['row0']);base=table[level,int(r['event'])]
        assert int(base['source'])==q['source'][idx]and int(base['receiver'])==q['receiver'][idx]
        assert abs(float(base['path_length_mm'])-h['path_mm'][idx])<1.e-5
        f=h['launch'][idx];R=h['own_tail'][rev[idx]]
        L=float(r['section_um']);k=np.zeros((3,3));k[0,0]=e[idx,0]*q['k0_ratio'][idx]
        k[1:,1:]=e[idx,1]*q['odd_ratio'][idx]
        U=sine(k,L);em=1j*U@f
        z=R@em*10.**(-.005*h['path_mm'][idx]/20.)
        u=db(energy(em));w=db(energy(z));a=float(base['section_mixed_db']);b=float(base['post_guided_db'])
        out.append(dict(board=tag,source=int(r['source']),receiver=int(r['receiver']),event=r['event'],level=level,
          row0=idx,midpoint_local_db=u,previous_local_db=a,midpoint_post_db=w,previous_post_db=b,local_change_db=u-a,
          post_change_db=w-b,sine_minus_linear_db=db(energy(em)/energy(L*k@f)),new_anchor_only=True,absolute_valid=False))
    return out
def metrics(tag,q,p,key,level,scope,mask):
    ids=np.flatnonzero(mask)
    if not len(ids):return None,[]
    i=q['source']-1;j=q['receiver']-1
    ord0=np.lexsort((-p[ids],j[ids]));ix=ids[ord0]
    ends,first=np.unique(j[ix],return_index=True);dom=ix[first];peak=ids[np.argmax(p[ids])]
    c=np.bincount(j[ids],minlength=1024);a=np.bincount(j[ids],weights=p[ids],minlength=1024)
    assert abs(np.sum(p[ids])/np.sum(a)-1)<1.e-10
    assert np.array_equal(c>0,a>0)
    rec=a[ends];m=int(np.argmax(rec));v=ends[m];d=dom[m];z=a[v]
    basis=dict(board=tag,level=level,scope=scope,model=key)
    summary=dict(**basis,covered_pairs=len(ids),covered_receivers=len(ends),missing_pairs=1047552-len(ids),
       source=i[peak]+1,receiver=j[peak]+1,pair_peak_db=db(p[peak]),pair_peak_row0=peak,
       victim=v+1,source_for_victim=i[d]+1,primary_share=p[d]/z,primary_row0=d,rx_peak_db=db(z),rx_mean_db=db(np.mean(rec)),
       rx_p95_db=db(np.quantile(rec,.95)),rx_p99_db=db(np.quantile(rec,.99)),sum_mask_power=rec.sum(),
       strict_upper_bound=False,absolute_valid=False)
    stations=[]
    if scope=='strict'and key in ('scalar_1pct','scalar_best_readout','signed_3mode','signed_port0'):
        for b,di in zip(ends,dom):
            stations.append(dict(**basis,receiver=b+1,n_sources=c[b],power=a[b],pressure_db=db(a[b]),main_source=i[di]+1,
                  main_power=p[di],main_share=p[di]/a[b],absolute_valid=False))
    return summary,stations
def run(tag):
    d,pressure=getpaths(tag)
    q,root,refs=take(tag);count=len(q['source'])
    table={(r['level'],int(r['event'])):r for r in cread(REF)if r['board']==tag}
    files=[Path(__file__),HERE/'board_base.py',HERE/'signed_frame.py',HERE/'signed_basis.py',DB0/'checks.json',DB0/'kernel.npz',
           d/'checks.json',d/'samples.npz',d/'anchors.csv',RAD,pressure,REF]
    rows=[];visits=[];summary=[];rx=[];archive={};reference=None;p0=None
    for dim in DIMS:
        level=f'h{dim}w';files.append(sel(tag,dim))
        h=read(tag,dim,q)
        values,section,terms=apply_one(q,h,root)
        visits.extend(anchors(tag,q,refs,table,h,level))
        if dim==28:p0=values[BASE]
        for scope,mask in variant(q):
            for key,p in values.items():
                result,t=metrics(tag,q,p,key,level,scope,mask)
                if result:summary.append(result);rx.extend(t)
        archive[level+'_section']=section;archive[level+'_port_terms']=terms
        archive[level+'_pressure']=np.stack(list(values.values()),axis=1)
        archive[level+'_incident']=h['launch'];archive[level+'_receiver_suffix']=h['own_tail'][q['reverse_row0']]
        for k,(s,r) in enumerate(zip(q['source'],q['receiver'])):
            p=values[BASE][k]
            cols={key+'_db':db(z[k])for key,z in values.items()}
            rows.append(dict(board=tag,source=s,receiver=r,row0=k,level=level,
              priority=(s,r)in PRIORITY.get(tag,[]),stress_strict=q['strict'][k],exact_co=q['exact_co'][k],angle_deg=q['angle_deg'][k],
              nearest_um=q['gap_um'][k],azimuth_deg=q['azimuth_deg'][k],source_s_um=q['station_um'][k],
              receiver_s_um=q['station_um'][q['reverse_row0'][k]],contact=q['class_names'][q['area_class_index0'][k]],
              total_path_mm=h['path_mm'][k],incoming_odd_fraction=energy(h['launch'][k,1:])/energy(h['launch'][k]),**cols,
              change_from_h28_db=db(p/p0[k]),orientation_change_db=db(values['oriented_local'][k]/values['scalar_frozen_launch'][k]),
              oriented_tail_change_db=db(p/values['scalar_best_readout'][k]),Y_span_db=db(values['Y_phase_align'][k]/values['Y_phase_cancel'][k]),
              readout_mode_interference_db=db(p/values['independent_modes'][k]),
              core_view_shift_db=db(values['receiver_view'][k]/values['source_view'][k]),absolute_valid=False))
    active=np.zeros((1024,1024),bool);active[q['source']-1,q['receiver']-1]=True
    strict=np.zeros_like(active);strict[q['source']-1,q['receiver']-1]=q['strict']
    for k in ('source','receiver','strict','exact_co','station_row0','reverse_row0','gap_um','station_um','angle_deg'):archive[k]=q[k]
    np.savez_compressed('powers.npz',**archive,models=np.array(MODEL),broad_mask=active,strict_mask=strict,
            radial_amplitudes=root,mode_order=np.array(['0','X','Y']))
    for key,records in [('samples',rows),('summary',summary),('stations',rx),('anchors',visits)]:cwrite(key+'.csv',records)
    cwrite('sources.csv',manifest(files))
    main=[r for r in rows if r['stress_strict'] and r['level']=='h28w']
    drift=[abs(r['change_from_h28_db']) for r in rows if r['stress_strict']and r['level']=='h24w']
    jwrite('checks.json',dict(board=tag,directed=len(main),broad=count,scenarios=len(summary),models=list(MODEL),
      midpoint_co_controls=len(visits),max_co_post_change_db=max(abs(x['post_change_db'])for x in visits),
      largest_h24_h28_db=max(drift),h24_h28_gt_1db=sum(t>1. for t in drift),
      stations='nearest station, conditional angular response held along radial exposure, complex scalar input and local suffix',
      scope='Reads only covered receivers. No zero fill for excluded channels. Source sums use incoherent powers.',
      omitted='cross-family coupling, changes in fields with position, phase slip, radiative fields, vector polarization, additional interactions',
      pressure_only=True,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1])
