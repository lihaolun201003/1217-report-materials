"""Independent Fourier, real-space and four-face comparisons on matched finite O2 slabs."""
from board_base import *
from bare_contrast import OTHER,INPUT,MODE,SEM,table
from scipy.special import logsumexp
import numpy as np
from numpy.linalg import norm
from collections import defaultdict
def schedule(tag,levels):
    names=['real_slab_'+k for k in 'CMF']+['faces_'+k for k in levels]
    return feed(tag,[(tag,'slab_summary.py',[levels],
      ['checks.json','controls.csv','volume.csv','elements.csv','reversal.csv','balance.csv','boundaries.csv','aperture.csv',
       'cutoffs.csv','summary.csv','arrays.npz','sources.csv','catalog_items.json'],
      dict(lane='post',priority=9.17,ram=310,deps=['board_'+n for n in names]))])
def verify(d,files,names):
    j=jread(d/'task.json');assert j['state']=='COMPLETED'
    files.append(d/'task.json')
    for name in names:
        f=d/name
        assert sha(f)==j['outputs'][name]
        files.append(f)
def tail_log(R,g,nu):
    # The Green representation uses an L2 normalized mode under the scalar isolated-core assumption.
    # K0(x) <= sqrt(pi/(2 x)) exp(-x), K1(x) <= sqrt(pi/(2(x-1))) exp(-x), x>1.
    # The latter follows from cosh u <= exp(u^2/2) in the integral over exp(-x cosh u).
    # Replace both denominators by the smaller one and integrate the radial majorant outside R.
    a=3.5*np.sqrt(2.);u=g*(R-a)
    assert min(u)>1.
    constant=np.log(nu*7./(2.*np.pi))+.5*np.log(np.pi/(2.*(u-1.)))+g*a
    return constant-g*R+.5*np.log(2.*np.pi*(R/(2.*g)+1./(4.*g**2)))
def outside(d,r):
    a=np.deg2rad(float(r['angle_deg']));c=np.cos(a);s=abs(np.sin(a));source=r['surface']=='source'
    pad=float(r['pad_um'])-.000001
    if r['numerical_support_intersects']=='True':
        # Outside the union-containing rectangle both core radii exceed pad.
        rs=rr=pad
    else:
        # The allowed half-plane is already well outside both modeled transverse supports.
        lo=float(r['clip_start_um']);hi=float(r['clip_end_um']);x0=float(r['other_center_um'])
        dist=lambda x:max(0.,lo-x,x-hi)
        own=dist(0.)-1.e-6;oth=dist(x0)*c-1.e-6
        assert min(own,oth)>=pad-.0001
        rs,rr=(own,oth)if source else(oth,own)
    # The isolated X and Y modes have the same stored evanescent decay constant.
    assert len(d['gamma'])==2 and len(d['beta'])==3 and d['beta'][1]==d['beta'][2]
    g=d['gamma'][[0,1,1]];b=d['beta'];nu=float(d['nu'])
    ls=tail_log(rs,g,nu);lr=tail_log(rr,g,nu)
    # Cauchy-Schwarz in the face chart. The tilted cross-section contributes 1/sqrt(cos).
    factor=b[None,:]+c*b[:,None]+s*g[:,None]if source else c*b[None,:]+b[:,None]+s*g[None,:]
    coeff=factor/(2*np.sqrt(c*np.outer(b,b)))
    maxlog=ls[None,:]+lr[:,None]+np.log(coeff)
    fro=.5*logsumexp(2*maxlog)
    out=dict(board=r['board'],source=r['source'],receiver=r['receiver'],grid=r['grid'],face=r['surface'],side=r['side'],
       support_intersects=r['numerical_support_intersects'],min_source_radius_um=rs,min_receiver_radius_um=rr,
       log_frobenius_omission=fro,model_aperture_omission_db=20./np.log(10)*fro,absolute_valid=False)
    return fro,out
def run(levels):
    files=[Path(__file__),HERE/'board_base.py',HERE/'bare_contrast.py',HERE/'bare_faces.py',HERE/'flux_fields.py',MODE,SEM/'spectral.py',
       OTHER/'operators.csv',OTHER/'summary.csv',OTHER/'task.json',INPUT/'overlap.csv',INPUT/'bare_aligned.csv',INPUT/'task.json']
    d=table(MODE);c=[];raw=[];balance=[];reversal=[];elements=[];bounds=[];summary=[];surfaces=[];data={};cutoffs=[]
    key=lambda r:(int(r['source']),int(r['receiver']))
    for k in 'CMF':
        folder=JOB/f'real_slab_{k}'
        verify(folder,files,['checks.json','operators.npz','results.csv','reversal.csv','elements.csv'])
        trial=jread(folder/'checks.json')
        raw.extend(cread(folder/'results.csv'));reversal.extend(cread(folder/'reversal.csv'));elements.extend(cread(folder/'elements.csv'))
        z=table(folder/'operators.npz');data.update({'volume_'+k+'_'+name:val for name,val in z.items()})
        c.append(dict(domain='real_volume',level=k,relative_vs_order16=trial['largest_relative_matrix_16'],relative_vs_order20=trial['largest_relative_matrix_20'],
          largest_pre_alpha_change_db=trial['largest_post_difference_db'],role_reversal_error=trial['largest_role_reversal_error']))
    widths={};peak_bound={}
    for k in levels:
        folder=JOB/f'faces_{k}';verify(folder,files,['checks.json','operators.npz','boundaries.csv','modes.csv','balance.csv'])
        trial=jread(folder/'checks.json');m=cread(folder/'boundaries.csv');surfaces.extend(m)
        balance.extend(cread(folder/'balance.csv'))
        z=table(folder/'operators.npz');data.update({'flux_'+k+'_'+name:v for name,v in z.items()})
        budget=defaultdict(list)
        for r in m:
            log,stats=outside(d,r);bounds.append(stats);budget[key(r)].append(log)
        for (i,j),q in budget.items():
            assert len(q)==4
            row=next(r for r in balance if key(r)==(i,j)and r['grid']==k)
            total=logsumexp(q)*20./np.log(10)
            mid=float(row['adjusted_source_port_pre_alpha_db'])
            cutoffs.append(dict(board='O2',source=i,receiver=j,grid=k,face_count=len(q),sum_four_aperture_omission_db=total,
                      relative_to_adjusted_pre_alpha_db=total-mid,surface_overlap_db=mid,absolute_valid=False))
            peak_bound[k,i,j]=total
        c.append(dict(domain='four_faces',level=k,relative_flux_error=trial['max_relative_flux_error'],relative_readout_error=trial['max_relative_readout_error'],
                      omitted_faces=trial['omitted_far_faces'],most_conservative_aperture_db=max(row['sum_four_aperture_omission_db']for row in cutoffs if row['grid']==k)))
    for p in cread(INPUT/'bare_aligned.csv'):
        i,j=key(p);pair=(i,j);a=next(x for x in balance if x['grid']==levels[-1]and key(x)==pair)
        u,v=[next(x for x in raw if key(x)==pair and x['tier']=='F'and x['integrated_core']==z)for z in ('emitter','receiver')]
        c0=float(u['post_pre_alpha_db']);c1=float(v['post_pre_alpha_db']);r0=float(a['adjusted_source_port_pre_alpha_db']);r1=float(a['adjusted_receiver_port_pre_alpha_db'])
        previous=next(x for x in balance if x['grid']==levels[-2]and key(x)==pair)
        delta=r0-float(previous['adjusted_source_port_pre_alpha_db'])
        out=dict(board='O2',source=i,receiver=j,yaw_deg=p['signed_receiver_in_source_deg'],dy_um=p['dy_um'],
            volume_order='F',face_order=levels[-1],emitter_pre_alpha_db=c0,receiver_pre_alpha_db=c1,
            bulk_emitter_minus_receiver_db=c0-c1,raw_side_pass_1db=abs(c0-c1)<=1.,
            incoming_pre_alpha_db=a['incoming_port_pre_alpha_db'],outgoing_pre_alpha_db=a['outgoing_port_pre_alpha_db'],
            adjusted_emitter_pre_alpha_db=r0,adjusted_receiver_pre_alpha_db=r1,adjusted_grid_db=delta,
            closure_relative=a['relative_flux_error'],readout_relative=a['relative_readout_error'],
            model_lateral_aperture_omitted_db=peak_bound[levels[-1],i,j],
            absolute_status='UNRESOLVED',absolute_valid=False)
        summary.append(out)
    ledger=[]
    desc={'controls':'volume and aperture checks, separate controls','volume':'independent direct volume compared with 04 Fourier solver',
      'elements':'complex 3 by 3 entries','reversal':'swapped roles with conjugate transpose and negative sign',
      'balance':'four-face overlap added on the correct side','boundaries':'raw face terms at all transverse supports',
      'aperture':'single omitted tail, exact scalar isolated-mode model only','cutoffs':'conservative sum of omitted face amplitudes in scalar model only',
      'summary':'six directed finite skew slabs before material attenuation','arrays':'operators for all face and volume calculations'}
    for name,items in [('controls',c),('volume',raw),('elements',elements),('reversal',reversal),('balance',balance),('boundaries',surfaces),
                       ('aperture',bounds),('cutoffs',cutoffs),('summary',summary)]:
        cwrite(name+'.csv',items)
    np.savez_compressed('arrays.npz',**data)
    for name,phrase in desc.items():
        ledger.append(dict(board='O2',section='real_structure',kind='finite_slabs_'+name,name=name+('.npz'if name=='arrays'else'.csv'),
            units='um, degrees, dB, relative amplitude or complex field',scope=phrase,tier='finite_straight_scalar_flux',
            status='PARTIALLY_VALIDATED',notes='Contact-normal histories, no attenuation. Lateral omission bounds apply only to the modeled face integrals. No device guarantee.'))
    jwrite('catalog_items.json',ledger);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(pairs=len(summary),last_grid=levels[-1],largest_adjusted_grid_change_db=max(abs(r['adjusted_grid_db'])for r in summary),
       largest_flux_residual=max(float(r['closure_relative'])for r in summary),
       largest_post_residual=max(float(r['readout_relative'])for r in summary),
       largest_omitted_model_tail_db=max(float(r['model_lateral_aperture_omitted_db'])for r in summary),
       raw_side_disagreement=sum(not r['raw_side_pass_1db']for r in summary),
       criterion='Wronskian closure only for the truncated straight isolated-mode equations. Absence of radiation, volume basis and quadrature errors are not bounded.',
       absolute_valid=False))
if __name__=='__main__':run(sys.argv[1])
