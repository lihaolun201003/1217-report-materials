"""Direct scalar mode-gauge comparison between the reduced route basis and 04/spectral.py."""
from board_base import *
from states import Engine
from flux_fields import Full,MODE,SEM,table
import numpy as np
from numpy.linalg import norm
def job():
    return feed('signed_gauge',[('signed_gauge','gauge_check.py',[],
        ['checks.json','overlap.csv','bare_aligned.csv','gram.npz','sources.csv','catalog_items.json'],
        dict(lane='post',priority=8.95,ram=405,deps=['board_bare_angles','board_flux_field_probe']))])
def pack(a):
    return json.dumps(np.stack((a.real,a.imag),axis=-1).tolist())
def decode(s):
    x=np.array(json.loads(s));return x[...,0]+1j*x[...,1]
def run():
    model=Full(table(MODE))
    b0=np.array([jread(SEM/'sem_board/meta.json')['model'][k]['beta']for k in (0,1,1)])
    assert max(abs(model.d['beta']-b0))<1.e-10
    d=JOB/'bare_angles';files=[Path(__file__),HERE/'board_base.py',HERE/'flux_fields.py',HERE/'angular_basis.py',HERE/'states.py',
     SEM/'spectral.py',MODE,SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',SEM/'sem_board/meta.json',d/'straight.csv',d/'coordinates.csv',d/'task.json']
    checks=[];arr={};b28=None
    for n in (24,28,32):
        E=Engine(n);z=E.z
        x,y=np.meshgrid(z.x,z.x);w=np.sqrt(np.outer(z.weights,z.weights))
        actual=model(x.ravel(),y.ravel())[0]*w.ravel()
        phi=np.stack([(z.U@u.reshape(n,n)@z.U.T).ravel()for u in z.modes])
        gram=actual@actual.T
        overlap=actual@phi.T
        sign=np.sign(np.diag(overlap))
        A=overlap/norm(actual,axis=1)[:,None]
        assert min(abs(np.diag(A)))>.99 and np.max(abs(A-np.diag(np.diag(A))))<1.e-8
        assert max(abs(phi@phi.T-np.eye(3)).ravel())<1.e-8
        arr['h'+str(n)+'_overlap']=overlap;arr['h'+str(n)+'_normalized']=A
        arr['h'+str(n)+'_spectral_gram']=gram;arr['h'+str(n)+'_axis_um']=z.x
        if n==28:b28=np.diag(sign)
        for k,key in enumerate(('F','X','Y')):
            checks.append(dict(level=f'h{n}w',mode=key,sign_to_04=int(sign[k]),overlap=overlap[k,k],normalized=A[k,k],
              quadrature_ref_power=gram[k,k],positive_side_weighted_moment=np.sum(phi[k]*w.ravel()*[np.ones_like(x),x,y][k].ravel()),
              carrier_um_inv=z.B,beta_history=E.beta[1,k]+z.B,beta_04=b0[k],beta_difference=E.beta[1,k]+z.B-b0[k]))
    r=cread(d/'straight.csv');meta=[]
    for p in r:
        f=decode(p['incident_modals']);R=decode(p['receiver_suffix'])
        a=b28@f;b=b28@R@b28
        meta.append(dict(**p,incident_04=pack(a),suffix_04=pack(b),common_B_um_inv=checks[3]['carrier_um_inv'],
            source_lead_um=100.,receiver_lead_um=100.,reference='two common-normal footpoints, no external material loss, carrier removed'))
    cwrite('overlap.csv',checks);cwrite('bare_aligned.csv',meta);np.savez_compressed('gram.npz',**arr)
    cwrite('sources.csv',manifest(files))
    jwrite('catalog_items.json',[dict(board='O2',section='mode_conversion',kind='gauge_'+n.split('.')[0],name=n,units='dimensionless, 1/um, um',
        scope='local 0, X, Y sign mapping between route Galerkin basis and 04 SEM',tier='direct_basis_check',status='PARTIALLY_VALIDATED',
        notes='Phase signs only. Common carrier and material attenuation must be restored separately.')for n in ('overlap.csv','bare_aligned.csv','gram.npz')])
    jwrite('checks.json',dict(minimum_overlap=min(abs(v['normalized'])for v in checks),h28w_to_spectral_04=b28.tolist(),
          all_signs=[v['sign_to_04']for v in checks],boundary_and_basis_differences=True,absolute_valid=False))
if __name__=='__main__':run()
