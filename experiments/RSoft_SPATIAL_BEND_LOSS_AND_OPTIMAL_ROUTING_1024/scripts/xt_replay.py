"""Recompute the overlap diagnostics from the compact, tracked complex-array file.
Use normal equations and the inverse Gram matrix, independently of orthogonal basis order."""
from common import *
from numpy.linalg import norm
D=ROOT/'10_crosstalk_validation/modal'
def check():
    rows=cread(D/'odd_receiver.csv')
    abc=cread(D/'odd_extended.csv')
    assert [v['tier'] for v in rows]==[v['tier'] for v in abc]==['C','M','F','pad']
    errors=[]
    with np.load(D/'odd_receiver.npz') as f:
        for r,s in zip(rows,abc):
            t=r['tier']
            def select(z):
                name=t+'_'+z
                if name not in f.files:
                    assert t=='F' and z in ['x','y','e','B'];name='M_'+z
                return f[name]
            mode=select('e')
            x,y=select('x'),select('y')
            assert len(x)*len(y)==mode.size and abs(norm(mode)-1.)<1.e-11
            Phi=select('B')
            assert norm(Phi@Phi.T-np.eye(3))<1.e-11
            v,w=select('active'),select('blank')
            projected=Phi@mode
            G=Phi@Phi.T-projected[:,None]*projected[None,:]
            def calc(h):
                p=Phi@h-projected*(mode@h)
                return 10*np.log10(np.vdot(p,np.linalg.solve(G,p)).real/float(r['input_odd']))
            aligned=v-w*(mode@v)/(mode@w)
            assert abs(mode@aligned)<1.e-12
            track=cread(D/('odd_extended_'+t+'.csv'))
            assert track[0]['s_um']=='0.0' and abs(float(track[-1]['s_um'])-6750.)<.01
            for q in track:
                assert abs(sum(float(q[k]) for k in ['oddY','oddX','p0'])-float(q['native']))<1.e-14
            for name,val in dict(orthogonal_db=calc(v),orthogonal_blank_db=calc(w),
                           blank_aligned_db=calc(aligned),raw_db=10*np.log10(norm(Phi@v)**2/float(r['input_odd'])),
                           monitor_db=10*np.log10(float(track[-1]['native'])),blank_db=10*np.log10(float(track[-1]['blank']))).items():
                errors.append(abs(val-float(r[name])))
            assert float(r['monitor_db'])==float(s['active_db'])
    assert len(errors)==24 and max(errors)<1e-9
    print(len(errors),'endpoint checks, largest delta',max(errors))
if __name__=='__main__':check()
