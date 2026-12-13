"""Independent two-guide paraxial experiment, one unbroken 2D transverse
field. Propagate along the actual source input, the parallel interval
and the actual receiving arm. The departing and approaching guides remain
in the calculation through a user-controlled extended absorbing region.
No modal reinitialization, transfer-port projection, or cropped restart.

This is a supplementary scalar model in the same transported frame as
the native two-core check. Only the two relevant guide portions are
represented; directivity and the entire board remain unmeasured.
"""
from common import *
from postbeam import read_field,ortho_projector
from beam import BFILES
from radiation_exit import extend
from branch_audit import D,BOARDS,db,temporal,transfer_lookup
from scipy import fft
from scipy.interpolate import RegularGridInterpolator
import argparse,psutil
FOLDER=D/'open_boundary'
Q=S/'queues'/'open_pair'
HOME=S/'expanded_pair'
SETTINGS={'C':(.35,1.,24.5,21.),'M':(.25,1.,24.,21.),'F':(.25,.5,24.,21.),
          'CW':(.35,1.,24.5,35.),'MW':(.25,1.,24.,35.),'FW':(.25,.5,24.,35.)}
def aperture(u,h,pad):
    i=math.floor(min(u,0.)/h)-round(pad/h)
    j=math.ceil(max(u,0.)/h)+round(pad/h)
    return h*np.arange(i,j+1)

def fraction(x,center,w,h):return np.clip((.5*(w+h)-abs(x-center))/h,0.,1.)
def split(q,left,right):
    """Constant terms and analytically moving wall on each interval.
    Stop including the remote arm only once its whole core is outside the
    expanded rectangle. Return the physical offset frame arc sequence.
    """
    I=q['entrance_radius_um'];O=q['exit_radius_um'];u=q['dx']
    R=q.get('departing_arc_um')
    A=I*math.acos((I-u-3.5)/(I-left+2.))
    assert (I-u)*math.tan(A/I)<q['entrance_available_um'] and A/I<.14
    if R:
        B=math.sqrt((R+3.5)**2-(R-right-2.)**2)
        assert R*math.asin(B/R)<q['exit_available_um'] and B/R<.14
    else:
        B=O*math.acos((O-3.5)/(O-left+2.))
        assert O*math.tan(B/O)<q['exit_available_um'] and B/O<.14
    seq=q['seq'];assert len(seq)==(9 if R else 8)
    cut=seq[4];advance=seq[6]
    assert abs(sum(s[0] for s in seq[:5])-q['prefix_um'])<1e-7 and cut[0]>A
    assert seq[5][0]==q['overlap_um'] and advance[0]>B
    pre=[(s[0],s[1],s[2],True,False,'') for s in seq[:4]]
    pre.extend([(cut[0]-A,*cut[1:],True,False,''),
                (A,*cut[1:],True,False,'entry'),
                (seq[5][0],0.,0.,True,True,''),
                (B,*advance[1:],False,True,'peel'),
                (advance[0]-B,*advance[1:],False,True,'')])
    pre.extend([(s[0],s[1],s[2],False,True,'') for s in seq[7:]])
    assert abs(sum(s[0] for s in pre)-q['length_um'])<1e-6
    return pre
def wall(q,entry,t):
    radius=q.get('departing_arc_um') if not entry else None
    if radius:
        return (radius-math.sqrt((radius+3.5)**2-t**2),radius-math.sqrt((radius-3.5)**2-t**2))
    r=q['entrance_radius_um'] if entry else q['exit_radius_um']
    c=math.cos(t/r);x=q['dx'] if entry else 0.
    return r-(r-x+3.5)/c,r-(r-x-3.5)/c
def ensure(limit,job,n,tot,begin=False):
    while True:
        avail=psutil.virtual_memory().available/2**30
        cpu=psutil.cpu_percent(interval=.28 if begin else .09)
        free=shutil.disk_usage(S).free/2**30
        with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,avail,free,n,tot,job])
        if (Q/'stop').exists():raise InterruptedError('requested exit')
        if not (Q/'pause').exists() and avail>limit and free>18 and (not begin or cpu<86.):break
        time.sleep(16)
def solve(board,tier,live,record_tick=None,test=False):
    q=jread(D/BOARDS[board]/'C/projection.json')
    h,step,pad,outer=SETTINGS[tier]
    dx=q['dx'];dy=q['dy']
    x0=aperture(dx,h,pad);y0=aperture(dy,h,pad)
    x,ix,a=extend(x0,outer,h);y,iy,b=extend(y0,outer,h)
    frame=split(q,x[0],x[-1])
    assert abs(dx)>14 and abs(dy)>47
    def full(xc,yc):return np.outer(fraction(y,yc,7.,h),fraction(x,xc,7.,h))
    source=full(0.,0.);receiver=full(dx,dy)
    assert abs(source.sum()*h*h-49)<1e-7 and abs(receiver.sum()*h*h-49)<1.e-7
    X0,Y0=np.meshgrid(x0,y0)
    g,j,w,_=read_field(BASIS/BFILES[0])
    seed=RegularGridInterpolator((j,g),w,bounds_error=False,fill_value=0.)((Y0,X0))
    f=np.zeros((len(y),len(x)),np.complex128);f[iy,ix]=seed/(h*np.linalg.norm(seed))
    tx,cell,dev=ortho_projector(tuple(x0),tuple(y0))
    rx,_,dev2=ortho_projector(tuple(x0-dx),tuple(y0-dy))
    assert abs(cell-h*h)<1.e-9
    project=np.vstack([tx,rx]);del tx,rx
    k0=2*math.pi/1.31;B=k0*1.5;gamma=.12*(b[:,None]+a[None,:])
    lap=lambda n:-4*np.sin(math.pi*fft.fftfreq(n))**2/h**2
    freq=(lap(len(x))[None,:]+lap(len(y))[:,None])/(2*B)
    trans=np.exp(1j*step*freq)
    s=0.;samples=[];walls=[];steps=0;tic=time.monotonic()
    def observe(at,field):
        amps=project@field[iy,ix].ravel()
        pp=abs(amps)**2
        norm=np.vdot(field,field).real*h*h
        assert max(sum(pp[:3]),sum(pp[3:]))<=norm*(1+1.e-7)
        samples.append([at,norm,*pp,*amps.real,*amps.imag])
    observe(0.,f)
    assert samples[0][2]>.9999999
    for ci,(L,kx,ky,primary,passive,moving) in enumerate(frame):
        n=int(math.floor(L/step));rest=L-n*step
        base=1.5-1.503*(kx*x[None,:]+ky*y[:,None])
        if primary:base+=.0065*source
        if passive and live:base+=.0065*receiver
        dyn=moving and (moving=='peel' or live)
        if dyn:
            entry=moving=='entry'
            line=fraction(y,dy if entry else 0.,7.,h);rng=np.flatnonzero(line>1.e-8)
            cut=slice(rng[0],rng[-1]+1)
            assert np.max((source if entry else receiver)[cut])==0.
            b0=base[cut];by=line[cut]
            for t in np.linspace(0,L,17):
                l0,r0=wall(q,entry,t-L if entry else t)
                walls.append([s+t,l0,r0,dy if entry else 0.])
            if entry:
                assert walls[-17][2]<x[0]-.5 and abs(walls[-1][1]-dx+3.5)<1e-7
            else:assert abs(walls[-17][1]+3.5)<1e-7 and (walls[-1][2]<x[0]-.5 or walls[-1][1]>x[-1]+.5)
        local=0.
        for ds,count in ((step,n),(rest,1)):
            if ds<1e-9 or count<=0:continue
            fact=1j*k0*k0*ds/(4*B)
            H=np.exp(fact*(base**2-1.5**2)-.5*ds*gamma)
            HH=H**2;T=trans if ds==step else np.exp(1j*ds*freq)
            period=max(1,round(25./ds))
            if not dyn:f*=H
            for jj in range(count):
                if dyn:
                    t=local+(jj+.5)*ds
                    ll,rr=wall(q,entry,t-L if entry else t)
                    add=.0065*np.outer(by,fraction(x,.5*(ll+rr),rr-ll,h))
                    loc=np.exp(fact*add*(2*b0+add))
                    f*=H;f[cut]*=loc
                f=fft.fft2(f,overwrite_x=True,workers=1)
                f*=T
                f=fft.ifft2(f,overwrite_x=True,workers=1)
                last=jj+1==count
                read=(jj+1)%period==0
                if dyn:f*=H;f[cut]*=loc
                elif last:f*=H
                elif read:
                    observe(s+local+(jj+1)*ds,f*H)
                    f*=HH
                else:f*=HH
                if last or (read and dyn):observe(s+local+(jj+1)*ds,f)
                if record_tick and (jj+1)%2048==0:record_tick(s+local+(jj+1)*ds,q['length_um'])
            local+=ds*count;steps+=count
        assert abs(local-L)<1.e-6
        s+=L
        if record_tick:record_tick(s,q['length_um'])
        if test and ci==1:break
    samples=np.array(samples);power=samples[:,1]
    assert np.min(power)>0 and np.max(np.diff(power))<1.e-8 and abs(power[0]-1.)<1.e-8 and np.all(np.diff(samples[:,0])>0)
    if test:return samples
    assert abs(samples[-1,0]-q['length_um'])<1.e-7 and abs(s-q['length_um'])<1.e-7
    i=int(np.argmin(abs(samples[:,0]-q['prefix_um'])));k=int(np.argmin(abs(samples[:,0]-q['peel_um'])))
    assert abs(samples[i,0]-q['prefix_um'])+abs(samples[k,0]-q['peel_um'])<1.e-6
    v=samples[:,5:8].sum(1)
    out=dict(board=board,tier=tier,active=live,source=q['source'],victim=q['victim'],dx_um=dx,dy_um=dy,
        h=h,step=step,absorb_width=outer,damping=.12,nx=len(x),ny=len(y),steps=steps,length_um=s,
        launch_fund=samples[0,2],odd_share_entry=samples[i,3:5].sum()/samples[i,2:5].sum(),
        common_db=db(v[k]),output_db=db(v[-1]),output_fund_db=db(samples[-1,5]),output_oddY_db=db(samples[-1,7]),
        final_norm=power[-1],max_power_increase=max(np.diff(power)),n_observations=len(samples),
        runtime_s=time.monotonic()-tic,projection_def=sha(D/BOARDS[board]/'C/projection.json'),
        launch_sha=sha(BASIS/BFILES[0]),field_reset=False,absolute_pair_valid=False)
    return out,dict(samples=samples,wall_um=np.array(walls),x=x,y=y,output=f)


def compare(board,tier,output):
    a,b=output
    assert a['active'] and not b['active']
    with np.load(FOLDER/(a['key']+'.npz')) as g,np.load(FOLDER/(b['key']+'.npz')) as h:
        on,off=g['samples'],h['samples']
    assert np.array_equal(on[:,0],off[:,0])
    c=jread(D/BOARDS[board]/'C/projection.json')
    s=(on[:,0]-c['peel_um'])*.001
    x=on[:,5:8].sum(1);y=off[:,5:8].sum(1)
    assert np.nanmax(abs(on[on[:,0]<c['prefix_um']-2000.,1:5]-off[off[:,0]<c['prefix_um']-2000.,1:5]))<1.e-7
    p=temporal(s,x,y)
    edge=s>=s[-1]-.05
    floor=max(np.max(y[edge]),np.ptp(x[edge]))
    hit=transfer_lookup(board,c)
    alpha=float(hit['path_length_mm'])*.005
    a3=float(hit['outgoing_db_before_alpha'])
    suffix=on[:,0]>=c['peel_um']+5000
    return dict(board=board,tier=tier,source=c['source'],victim=c['victim'],carrier=a['key'],control=b['key'],
        entry_odd=a['odd_share_entry'],local_db=a['common_db'],local_control_db=b['common_db'],
        output_db=a['output_db'],output_fund_db=a['output_fund_db'],output_oddY_db=a['output_oddY_db'],
        output_control_db=b['output_db'],output_window_db=db(a['final_norm']),max_blank_after_5mm_db=db(max(y[suffix])),
        last_50um_margin_db=db(x[-1]/floor) if floor>0 else None,
        local_prediction_db=float(hit['local_3_db']),end_prediction_db=a3,discrepancy_pre_alpha_db=a['output_db']-a3,
        path_alpha_db=alpha,terminal_with_nominal_alpha_db=a['output_db']-alpha,**p)
def execute(tiers,run=False,final=False):
    for p in [Q,HOME,FOLDER]:p.mkdir(parents=True,exist_ok=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    code=sha(Path(__file__))
    plan=[[t,b,on] for t in tiers for b in BOARDS for on in [True,False]]
    if run:jwrite(Q/'plan.json',plan)
    data=[];results=[];tic=time.monotonic()
    for t,b,on in plan:
        key=f'{b}_{t}_'+('active' if on else 'blank')
        if on:runs=[]
        out=FOLDER/(key+'.npz');info=FOLDER/(key+'.json')
        def checkpoint(x,L):
            if not run:return
            jwrite(Q/'checkpoint.json',dict(completed=len(data),total=len(plan),active=[key] if L else [],
                    propagation_um=x,length_um=L,utc=utc(),elapsed=time.monotonic()-tic,failed=[]))
            if L:ensure(1.2,key,len(data),len(plan))
        if info.exists():
            r=jread(info)
            assert r['code']==code and r['compressed_sha']==sha(out)
            if run:assert r['raw_hash']==sha(HOME/(key+'.npz'))
        elif run:
            ensure(1.65,key,len(data),len(plan),True)
            print(utc(),'start',key,flush=True)
            r,payload=solve(b,t,on,record_tick=checkpoint)
            f=HOME/(key+'.npz')
            np.savez_compressed(f,**payload)
            np.savez_compressed(out,samples=payload['samples'],wall_um=payload['wall_um'])
            r.update(code=code,key=key,compressed_sha=sha(out),raw_hash=sha(f),archive=f.relative_to(S).as_posix())
            jwrite(info,r)
            print(utc(),'end',key,r['runtime_s'],r['common_db'],r['output_db'],flush=True)
        elif final:raise FileNotFoundError(info)
        else:continue
        data.append(r);runs.append(r);checkpoint(0,0)
        if not on and len(runs)==2:
            stat=compare(b,t,runs)
            results.append(stat)
            print('pair',key,stat['output_db'],stat['output_control_db'],stat['peak_difference_db'],flush=True)
            cwrite(FOLDER/'comparison.csv',results)
    if final:assert len(results)==2*len(tiers)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tiers',nargs='+',default=['C','M','CW','F','MW'])
    for k in ('run','final'):p.add_argument('--'+k,action='store_true')
    arg=p.parse_args();execute(arg.tiers,arg.run,arg.final)

