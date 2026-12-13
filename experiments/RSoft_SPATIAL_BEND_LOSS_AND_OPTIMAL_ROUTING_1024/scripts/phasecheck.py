"""Inter-mode beat drift and a controlled straight-length perturbation.
The optical state is never reset. The transpose (NOT Hermitian-adjoint) of
the output section supplies exact endpoint projections at each length.
"""
from field import basis,LEVELS,fft
from postbeam import *
from spatial import G
from collections import Counter
from scipy.signal import find_peaks
import argparse
def fit(s,rel):
    y=np.unwrap(np.angle(rel))
    b,a=np.polyfit(s-s[0],y,1)
    err=np.std(y-(a+b*(s-s[0])))
    return b,2*np.pi/abs(b),err
def analyze():
    geometry=jread(G/'centerlines.json')
    stats=[];power=[]
    for launch,file in [('legacy','legacy_launch_pairs.csv'),('verified','beam_pairs.csv')]:
        if not (NR/file).exists():continue
        for row in cread(NR/file):
            h=row['id'];t=row['tier']
            if h not in geometry or t not in ('C','M','F','U','X','direct22'):continue
            d=S/row['path']
            p=S/'field'/h/'F'/'trace.npz'
            if not p.exists():continue
            m=read_monitor(d)
            f=np.load(p)['trace'];lead=float(row['lead_um'])
            bend=geometry[h]
            for v in bend['analytic']:
                start=v['s0_mm']*1000;end=v['s1_mm']*1000
                i=np.argmin(abs(m[:,0]-lead-end));j=np.argmin(abs(f[:,0]-100-end))
                power.append(dict(source=launch,id=h,tier=t,index=v['i'],station_um=end,kind=v['kind'],
                     monitor_z_um=m[i,0],beam_p0=m[i,1],beam_oddx=m[i,3],beam_oddy=m[i,4],beam_window=m[i,2],
                     field_z_um=f[j,0],fft_p0=f[j,2],fft_oddx=f[j,3],fft_oddy=f[j,4],fft_window=f[j,5]))
                if v['radius_mm'] is not None or end-start<900:continue
                k=m[(m[:,0]>=lead+start+100)&(m[:,0]<=lead+end-100)]
                q=f[(f[:,0]>=100+start+100)&(f[:,0]<=100+end-100)]
                # The squared amplitude of each odd mode is checked before a phase is assigned.
                for odd in (1,2):
                    if min(np.median(k[:,2+odd]),np.median(q[:,2+odd]))<1.e-5:continue
                    a1,beat1,e1=fit(k[:,0],np.exp(1j*np.deg2rad(k[:,5+odd]-k[:,5])))
                    a2,beat2,e2=fit(q[:,0],(q[:,6+odd]+1j*q[:,9+odd])/(q[:,6]+1j*q[:,9]))
                    stats.append(dict(source=launch,id=h,tier=t,index=v['i'],axis='XY'[odd-1],
                         length_um=end-start,beam_rate_rad_um=a1,fftF_rate_rad_um=a2,
                         beam_beat_um=beat1,fftF_beat_um=beat2,phase_slip_deg=np.rad2deg((a1-a2)*(end-start)),
                         beam_exit_odd=m[i,2+odd],fftF_exit_odd=f[j,2+odd],
                         fit_rms_beam_rad=e1,fit_rms_fftF_rad=e2,
                         good_fit=bool(max(e1,e2)<.08 and np.sign(a1)==np.sign(a2) and 350<beat1<430 and 350<beat2<430)))
    cwrite(ME/'beat_lines.csv',stats);cwrite(ME/'joint_powers.csv',power)
    print('phase fits',len(stats),Counter(s['good_fit'] for s in stats))
    if (ME/'line117.csv').exists() and stats:displacement(stats)

def scan(seq,idx,cfg,straight=False):
    """Independent scalar complex-field solve for a family of lengths."""
    x,n2,modes,kin,absorb,meta=basis(cfg)
    k=2*math.pi/cfg.wave; B=k*cfg.no
    if straight:seq=[[a,0,0] for a,b,c in seq]
    chain=[[cfg.lead,0.,0.],*seq,[cfg.lead,0.,0.]]
    def prop(field,seg,reverse=False):
        L,kx,ky=seg
        g=kx*x[None,:]+ky*x[:,None]
        potential=1j*(k*k*(n2*(1-g)**2-cfg.no**2)+(kx*kx+ky*ky)*.25)/(2*B)-absorb
        n=int(L/cfg.ds)
        steps=[(n,cfg.ds),(1,L-n*cfg.ds)]
        for count,ds in (steps[::-1] if reverse else steps):
            if count==0 or ds<1.e-10:continue
            half=np.exp(potential*ds*.5);v=half*half
            free=np.exp(1j*kin*ds)
            field*=half
            for i in range(count):
                field=fft.fft2(field,overwrite_x=True,workers=1)
                field*=free
                field=fft.ifft2(field,overwrite_x=True,workers=1)
                field*=half if i==count-1 else v
        return field
    L,ax,ay=seq[idx]
    assert ax==0 and ay==0
    left=modes[0].astype(complex)
    for seg in chain[:idx+1]:left=prop(left,seg)
    tests=[]
    for v in modes:
        right=v.astype(complex)
        for seg in chain[idx+2:][::-1]:right=prop(right,seg,True)
        tests.append(right.ravel())
    tests=np.array(tests)
    out=[]
    last=0.
    for d in np.arange(-300,302,2):
        now=L+d
        left=prop(left,[now-last,0.,0.]);last=now
        p=abs(tests@left.ravel())**2
        assert p.sum()<=1.0000001
        out.append([d,p[0],p.sum(),p[1],p[2]])
    return np.array(out)
def scan117():
    h='7af77ab6cc2effea94d0'
    seq=jread(G/'centerlines.json')[h]['sequence'];cfg=LEVELS['F']
    sample=scan(seq,2,cfg)
    ref=scan(seq,2,cfg,True)
    y=db(sample[:,1:3],ref[:,1:3])
    old=jread(S/'field'/h/'F'/'result.json')
    err=np.max(abs(y[150]-np.array([old['fund_db'],old['guided_db']])))
    assert err<2.e-8,err
    rows=[dict(id=h,change_in_line_um=q[0],line_length_um=seq[2][0]+q[0],
         sample_fund=q[1],sample_guided=q[2],sample_x=q[3],sample_y=q[4],
         ref_fund=r[1],ref_guided=r[2],fund_db=v[0],guided_db=v[1]) for q,r,v in zip(sample,ref,y)]
    cwrite(ME/'line117.csv',rows)
    jwrite(ME/'line117_check.json',dict(unperturbed_max_replay_error_db=err,n=len(rows),fund_range_db=np.ptp(y[:,0]),guided_range_db=np.ptp(y[:,1])))
    print('phase-sensitive line',err,np.ptp(y,axis=0))
def displacement(stats):
    h='7af77ab6cc2effea94d0'
    series=cread(ME/'line117.csv')
    u=np.array([float(r['change_in_line_um']) for r in series])
    y=np.array([float(r['fund_db']) for r in series])
    results=[]
    for x in stats:
        if x['id']!=h or x['axis']!='Y' or not x['good_fit']:continue
        filename='legacy_launch_pairs.csv' if x['source']=='legacy' else 'beam_pairs.csv'
        actual=next(float(r['fund_db']) for r in cread(NR/filename) if r['id']==h and r['tier']==x['tier'])
        dl=x['length_um']*(x['beam_rate_rad_um']/x['fftF_rate_rad_um']-1)
        if min(u)<=dl<=max(u):
            estimated=np.interp(dl,u,y)
            results.append(dict(**x,axis_stretch_equivalent_um=dl,beam_fund_db=actual,scalarF_db=y[150],
                  equivalent_phase_fund_db=estimated,raw_residual_db=y[150]-actual,remaining_residual_db=estimated-actual))
    cwrite(ME/'line117_diagnosis.csv',results)
if __name__=='__main__':
    if '--scan' in sys.argv:scan117()
    analyze()

