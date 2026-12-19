"""Distinguish physical-cut overlaps from finite square templates and the saved short RSoft basis files."""
from board_base import *
from local_faces import GE,MODE,SEM,Full,table,norm,norminv
from paired_control import BASIS,BFILES,surface
from native_projection import qpow
import numpy as np,time
BASE=JOB/'local_face_F'
def task(label):
    return ('aperture_'+label,'aperture_modes.py',[label],['checks.json','aperture.csv','amplitude.npz','calibration.csv','sources.csv'],
      dict(lane='num',priority=12.24 if label=='C'else 12.25,group='board_true_core',limit=3,ram=464,timeout=5200,
       deps=['board_local_face_F','board_local_face_state']+([]if label=='C'else['board_aperture_C'])))
def relative(F,point,H,X,Y):
    s,t,r=(np.column_stack([X-point[0],Y-point[1],np.zeros_like(X)])@H).T
    return F(s,t)[0]*np.sqrt(H[2,2])*np.exp(1j*F.d['beta'][:,None]*r)
def matrix(R,S,W):
    g=(R.conj()*W)@R.T
    G=norminv(g)
    return G@((R.conj()*W)@S.T),max(abs(np.diag(g)-1.)),G
def solve(F,d,U,V,g,h,short):
    a=np.arange(-56.,56.+h*.1,h);X,Y=np.meshgrid(a,a)
    X=X.ravel();Y=Y.ravel()
    rho=np.maximum(abs(X),abs(Y));post={}
    source=relative(F,(0.,0.),U,X+d[0],Y+d[1]);source=norminv(g[:3,:3]).T@source
    receive=relative(F,(0.,0.),V,X,Y)
    rad=[24.,32.,40.,48.,56.]
    for r in rad:
        m=rho<=r
        w=h*h*np.where(abs(X[m])==r,.5,1.)*np.where(abs(Y[m])==r,.5,1.)
        post[f'sem_{round(r)}']=matrix(receive[:,m],source[:,m],w)[:2]
    m=rho<=24.
    w=h*h*np.where(abs(X[m])==24.,.5,1.)*np.where(abs(Y[m])==24.,.5,1.)
    assert short.shape==(3,m.sum())
    t=(X[m]*V[0,2]+Y[m]*V[1,2])[None,:]
    for tag,k in [('file_n15',np.full(3,1.5*2.*np.pi/1.31)),('file_beta',F.d['beta'])]:
        a=short*np.exp(1j*k[:,None]*t)
        post[tag]=matrix(a,source[:,m],w)[:2]
    return post
def run(label):
    h=.5 if label=='C'else .25;F=Full(table(MODE))
    x=np.arange(-24.,24.+h*.1,h);X,Y=np.meshgrid(x,x)
    b=surface(x,x).reshape(3,-1)
    prescribed=F(X.ravel(),Y.ravel())[0]
    G=(prescribed.conj()@b.T)*h*h
    unit=np.diag(G);unit=unit.conj()/abs(unit)
    short=b.astype(complex)*unit[:,None]
    overlap=np.diag(prescribed.conj()@short.T)*h*h
    assert min(overlap.real)>.95 and max(abs(overlap.imag))<1.e-8
    calibration=[]
    for j,key in enumerate('FXY'):
        calibration.append(dict(mode=key,file=BFILES[j],grid_um=h,sign_real=unit[j].real,sign_imag=unit[j].imag,
         mode_overlap=overlap[j].real,maximum_off_diagonal=max(abs(np.delete(G[:,j],j))),file_power=qpow(short[j])*h*h))
    cwrite('calibration.csv',calibration)
    files=[Path(__file__),HERE/'board_base.py',HERE/'local_faces.py',HERE/'flux_fields.py',HERE/'paired_control.py',MODE,SEM/'spectral.py',
       *(BASIS/f for f in BFILES),BASE/'faces.csv',BASE/'operators.npz',BASE/'task.json',GE/'fields.npz',GE/'task.json']
    f=table(GE/'fields.npz');g=table(BASE/'operators.npz')
    cells={};rows=[];out={};start=time.monotonic()
    for r in cread(BASE/'faces.csv'):
        name=r['key']+'_';j=int(r['plane_row0']);key=name+r['plane']+'_'
        U,V,P,Q,y,R=[f[name+k][j]for k in ('U','V','P','Q','incoming','suffix')]
        stamp=b''.join(np.round(a,10).tobytes()for a in (U,V,Q-P))
        if stamp not in cells:cells[stamp]=solve(F,Q-P,U,V,g[key+'gram'],h,short)
        for method,(A,e)in cells[stamp].items():
            local=A@y;readout=R@local*10**(-.00025*float(r['power_path_mm']))
            out[key+method+'_transfer']=A;out[key+method+'_local']=local;out[key+method+'_post']=readout
            rows.append(dict(board=r['board'],source=r['source'],receiver=r['receiver'],key=r['key'],terminal=r['terminal'],plane=r['plane'],
                tier=label,grid_um=h,method=method,aperture_half_um=24. if method.startswith('file')else int(method.split('_')[-1]),
                square_source_center_gap_um=r['gap_on_cut_um'],receiver_diagonal_defect=e,overlap_norm=norm(A,2),
                projection_ceiling_db=db(norm(A,2)**2),fundamental_column_db=db(qpow(A[:,0])),oddY_column_db=db(qpow(A[:,2])),
                guided_leak_db=db(qpow(local)),full_guided_leak_db=r['guided_leak_db'],finite_minus_full_db=db(qpow(local))-float(r['guided_leak_db']),
                post_guided_leak_db=db(qpow(readout)),full_post_db=r['post_guided_leak_db'],matched_plane_source_only=True,
                measured_monitor=False,absolute_valid=False))
        if j==2:print(label,name,len(cells),round(time.monotonic()-start,2),flush=True)
    cwrite('aperture.csv',rows);np.savez_compressed('amplitude.npz',**out);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(tier=label,h_um=h,rows=len(rows),unique_planes=len(cells),absolute_valid=False,
       convention='Trapezoidal integration in a receiving square centered on the physical oblique plane. The shifted source uses the full normalized modes. The receiver is renormalized on each square.',
       templates='SEM transverse function with phase beta, or saved basis files centered in the computational frame with tilted phase. File phases aligned by diagonal overlap to F,+X,+Y.',
       meaning='Reprojection of the source-only isolated field. This does not reproduce native monitor internals or include propagation after the intervention.'))
if __name__=='__main__':run(sys.argv[1])
