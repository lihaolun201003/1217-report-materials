"""Dedicated straight-guide calibration, independent of all spatial examples.

Both odd modes are intentionally excited with the fundamental. Power/phase
stability is measured in each basis component. The relative phase gradient
is fitted after the transient. No such source is used to calculate insertion loss.
"""
from xt_native import execute_aux
from beam import exact_source,make
from study_jobs import CONFIGS
from postbeam import *
DEST=ME/'straight_beat'
BETA=['M','F','U','C','X','wide']
L=12000.
WEIGHTS=np.array([.90,.055,.045])
def incident():
    DEST.mkdir(exist_ok=True,parents=True)
    g=np.zeros((193,193))
    for f,w in zip(BFILES,WEIGHTS):
        x,y,b,_=read_field(BASIS/f)
        assert x[0]==-24 and x[-1]==24 and np.array_equal(x,y)
        g+=math.sqrt(w)*b/(np.linalg.norm(b)*.25)
    g/=np.linalg.norm(g)*.25
    f=DEST/'even_odd.dat'
    with f.open('w',encoding='ascii',newline='\n') as z:
        z.write('/rn,a,b/nx0/ls1\n/r,qa,qb\n')
        z.write('193 -24 24 0 OUTPUT_REAL_3D Wavelength=1.31\n193 -24 24\n')
        np.savetxt(z,g.T,fmt='%.12e')
    assert np.max(abs(g-read_field(f)[2]))<1.e-12
    return f
def stats(t,j,y):
    z=y[:,0];theta=np.unwrap(np.deg2rad(y[:,5+j]-y[:,5]))
    def fit(lo,hi):
        use=(z>=lo)&(z<=hi)
        x=z[use];a=theta[use]
        b,c=np.polyfit(x-x.mean(),a,1);res=a-(x-x.mean())*b-c
        return 2*np.pi/abs(b),b,float(np.sqrt(np.mean(res**2)))
    B,k,r=fit(1000,11500);a=fit(1000,6250);b=fit(6250,11500)
    assert 350<B<430 and k<0 and r<.02,(t,j,k,r)
    return dict(tier=t,axis='XY'[j-1],beat_um=B,rate_rad_um=k,phase_residual_rad=r,
                first_half_um=a[0],second_half_um=b[0],split_diff_um=abs(a[0]-b[0]),
                phase_for_60mm_rad=k*60000,input_fund=y[0,1],input_oddX=y[0,3],input_oddY=y[0,4],
                input_window=y[0,2],output_window=y[-1,2],output_fund=y[-1,1],
                output_oddX=y[-1,3],output_oddY=y[-1,4])
def run(args):
    ans=[];src=incident()
    for t in args.levels:
        opt=CONFIGS[t]
        raw=exact_source(make([[L,0.,0.]],**opt,lead=0.,ref=True))
        raw=raw.replace(b'launch_file = basis0.dat',b'launch_file = even_odd.dat')
        raw=raw.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
        (DEST/(t+'.ind')).write_bytes(raw)
        label='beat_control';name='straight_'+t
        if args.run:
            d,m=execute_aux(name,raw,dict(length_um=L,tier=t,weights=WEIGHTS.tolist()),label=label,
                args=[f'monitor_step_size={opt["dz"]}'],auxiliary={'even_odd.dat':src})
        else:
            fs=[p for p in (S/label/name).glob('*/attempt-*/execution.json') if jread(p)['success'] and jread(p)['design_sha256']==sha(raw)]
            if not fs:
                if args.final:raise ValueError(t)
                continue
            d=fs[-1].parent;m=jread(fs[-1])
        assert m['success'] and sha(d/'even_odd.dat')==sha(src)
        assert all(sha(d/f)==m['outputs'][f] for f in ['out.mon','out.fld','design.ind'])
        q=read_monitor(d)
        assert abs(q[-1,0]-L)<.01 and np.max(abs(q[0,[1,3,4]]-WEIGHTS))<.002,q[0]
        for j in [1,2]:
            v=stats(t,j,q)
            ans.append(dict(**v,**opt,raw_path=d.relative_to(S).as_posix(),monitor_sha256=sha(d/'out.mon'),
               field_sha256=sha(d/'out.fld'),source_sha256=sha(src)))
            print(t,v['axis'],v['beat_um'],v['phase_residual_rad'],v['split_diff_um'],flush=True)
        cwrite(DEST/'calibration.csv',ans)
        np.savez_compressed(DEST/(t+'.npz'),native=q[::max(1,round(5/opt['dz']))])
    if args.final:assert len(ans)==2*len(BETA)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--levels',nargs='+',default=BETA)
    for k in ['run','final']:p.add_argument('--'+k,action='store_true')
    run(p.parse_args())

