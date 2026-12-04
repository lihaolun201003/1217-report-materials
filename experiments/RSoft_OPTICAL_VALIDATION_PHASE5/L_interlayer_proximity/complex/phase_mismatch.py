"""Local longitudinal phase mismatch for same-polarization scalar modes. No power predictions."""
import run_complex as m
import actual_complex as a
import numpy as np, scipy.sparse as sparse
from scipy.sparse.linalg import eigsh
from pathlib import Path
def modes(h):
    n=2*int(30/h)+1;t=(np.arange(n)-n//2)*h
    D=sparse.diags([np.ones(n-1),-2*np.ones(n),np.ones(n-1)],[-1,0,1])/h**2
    mat=sparse.kronsum(D,D)/(2*m.BETA)+sparse.diags((m.V*m.area(t,h)[:,None]*m.area(t,h)[None,:]).ravel())
    vals=eigsh(mat,k=3,which='LA',tol=2e-10,return_eigenvectors=False,v0=np.random.default_rng(20).normal(size=n*n))
    vals=np.sort(vals)+m.BETA
    assert abs(vals[0]-vals[1])<2e-7
    return vals[-1],np.mean(vals[:2])
def main():
    cases,_=a.load()
    cases['G4.1.2:0.408.2:5.0']={'signed_angle_deg':90.}
    betas={h:modes(h) for h in [.5,.35]}
    rows=[]
    for eid,ev in cases.items():
        theta=float(ev['signed_angle_deg'])
        for sign in [1,-1]:
            for output in [0,1]:
                d=[b[0]-sign*b[output]*np.cos(np.deg2rad(theta)) for b in betas.values()]
                rows.append(dict(event_id=eid,route_angle_deg=theta,input='A fundamental forward',output_mode=['B fundamental','B first odd doublet'][output],
                    B_route_direction=['backward','forward'][int(sign>0)],beta_input_um_inv=betas[.35][0],beta_receiver_um_inv=betas[.35][output],
                    local_mismatch_um_inv=d[-1],coarse_fine_change_um_inv=np.abs(d[-1]-d[0]),
                    local_pi_phase_length_um=np.pi/abs(d[-1]) if d[-1]!=0 else None,
                    model='frozen local tangents, axial projection onto A; no reflection or scattering coefficient'))
    m.write_csv(m.HERE/'local_phase_mismatch.csv',rows)
    print(betas)
if __name__=='__main__':main()
