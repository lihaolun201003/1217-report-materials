"""Independent expanded-window continuation of the measured common-end field.

Use the ENTIRE sampled BP complex field on the 2D transverse section.
Extend outside that aperture by zero. This is a declared truncation,
whose consequences must be tested with blanks. Never subtract blank
powers and never start from a fitted fundamental/odd-mode vector.
"""
from common import *
from postbeam import read_field,ortho_projector
from scipy import fft
import argparse,psutil
from functools import lru_cache
from branch_audit import D,OUT,BOARDS,db
FOLDER=OUT/'independent'
Q=S/'queues'/'radiation_exit'

def initial(board,tier,live):
    r,=[q for q in cread(D/'incident'/'high_risk_controls.csv') if q['board']==board and q['tier']==tier]
    path=S/r['active_path' if live else 'control_path']
    name=path/'out.fld';m=jread(path/'execution.json')
    assert sha(name)==m['outputs']['out.fld'] and sha(path/'out.mon')==m['outputs']['out.mon']
    x,y,w,z=read_field(name)
    h=float(r['h'])
    assert abs(z-float(r['length_um'])-float(r['pre_um']))<float(r['dz'])+.01
    assert abs(h-(x[1]-x[0]))<1e-9 and abs(h-(y[1]-y[0]))<1e-9
    with (path/'out.mon').open('rb') as fp:
        fp.seek(-600,2);v=np.array([float(b) for b in fp.read().splitlines()[-1].split()])
    assert len(v)==11 and abs(v[0]-z)<1.e-4
    q=jread(D/BOARDS[board]/'C/projection.json')
    assert abs(float(r['dx'])-q['dx'])<1e-7 and abs(float(r['dy'])-q['dy'])<1e-7
    return x,y,w,z,h,q,name,v

def extend(u,a,h):
    left=int(math.ceil(a/h))
    n=fft.next_fast_len(len(u)+2*left)
    grid=u[0]+(np.arange(n)-left)*h
    assert np.max(abs(grid[left:left+len(u)]-u))<1e-8
    # Keep the extension symmetric up to the FFT-friendly integer rounding.
    l=np.maximum(u[0]-grid,0)/(u[0]-grid[0])
    r=np.maximum(grid-u[-1],0)/(grid[-1]-u[-1])
    return grid,slice(left,left+len(u)),l**4+r**4

def phasefree(A,B):
    a=A/np.linalg.norm(A);b=B/np.linalg.norm(B)
    c=np.vdot(b,a)
    return float(np.linalg.norm(a-b*(c/abs(c))))

def solve(board,tier,on,stretch,ds,damping,sign=1,pilot=False,period=10.,duration=6000.):
    x0,y0,u,start,h,q,name,mon=initial(board,tier,on)
    X,ix,U=extend(x0,stretch,h);Y,iy,V=extend(y0,stretch,h)
    f=np.zeros((len(Y),len(X)),np.complex128)
    f[iy,ix]=u
    initial_norm=np.vdot(f,f).real*h*h
    scale=mon[2]/initial_norm
    assert abs(scale-1.)<.02
    # Keep the acceptance aperture exactly equal to the finite native window.
    proj,area,dev=ortho_projector(tuple(x0-q['dx']),tuple(y0-q['dy']))
    assert abs(area-h*h)<1.e-8
    records=[]
    def sample(z):
        P=abs(proj@f[iy,ix].ravel())**2*scale
        win=float(np.vdot(f,f).real*area*scale)
        assert P.sum()<=win*(1+1.e-7)
        records.append([z,win,*P,P.sum()])
    sample(0.)
    agreement=db(records[0][-1]/mon[8:11].sum())
    assert abs(agreement)<.08,agreement
    b=2*math.pi/1.31*1.5;delta=.0065
    k0=b/1.5;tx0=q['peel_um']-start
    assert abs(tx0)<1.01
    def lap(n):return -4*np.sin(math.pi*fft.fftfreq(n))**2/h**2
    free=np.exp(1j*sign*ds*(lap(len(X))[None,:]+lap(len(Y))[:,None])/(2*b))
    alpha=damping*(V[:,None]+U[None,:])
    fill=lambda x,x0,w:np.clip((.5*(w+h)-abs(x-x0))/h,0.,1.)
    core=np.outer(fill(Y,q['dy'],7.),fill(X,q['dx'],7.)) if on else np.zeros_like(alpha)
    bgr=1.5+delta*core
    y=fill(Y,0.,7.)
    jy=np.flatnonzero(y>1.e-10)
    sl=slice(jy[0],jy[-1]+1)
    assert np.max(core[sl])==0.
    assert abs(y.sum()*h-7.)<1e-6
    # Background and fixed receiver profile are common to all central steps.
    fact=sign*1j*k0*k0*ds/(4*b)
    gradient=float(board=='Z2177')*1.503*X/q['exit_radius_um']
    half=np.exp(fact*((bgr-gradient)**2-1.5**2)-.5*ds*alpha)
    initial_half=np.exp(fact*(bgr**2-1.5**2)-.5*ds*alpha)
    limit=20. if pilot else duration
    n=round(limit/ds)
    assert abs(n*ds-limit)<1.e-8
    gap=max(1,round(period/ds))
    max_extent=0.;t0=time.monotonic()
    qx=max(abs(X[0]),abs(X[-1]))+5
    for j in range(n):
        angle=(j+.5)*ds-tx0
        if angle<0:
            l,r=-3.5,3.5;H=initial_half;gr=0.
        elif board=='Z2177':
            # Straight source seen in the frame following the offset quarter bend.
            R=q['exit_radius_um'];c=math.cos(angle/R)
            if R*(1.-1./c)<-qx: l=r=0.
            else:l=R-(R+3.5)/c;r=R-(R-3.5)/c
            H=half;gr=gradient
        else:
            # Source leaves on a circular arc, the frame continues straight.
            R=q['departing_arc_um']
            if angle**2>2*(R+3.5)*qx:l=r=0.
            else:l=R-math.sqrt((R+3.5)**2-angle**2);r=R-math.sqrt((R-3.5)**2-angle**2)
            H=half;gr=gradient
        extra=r>l and r>X[0]-h and l<X[-1]+h
        if extra:
            # Keep the entire traversing source core until it leaves the
            # EXPANDED window. Vary the nominal 7 um projected wall width.
            cx=(l+r)/2.;width=r-l
            wx=fill(X,cx,width)
            if l>X[0]+h and r<X[-1]-h:assert abs(wx.sum()*h-width)<1e-6
            a=1.5-gr
            Hs=np.exp(fact*((a+delta*np.outer(y[sl],wx))**2-a**2))
            max_extent=max(max_extent,abs(cx))
        f*=H
        if extra:f[sl]*=Hs
        f=fft.fft2(f,overwrite_x=True,workers=1)
        f*=free
        f=fft.ifft2(f,overwrite_x=True,workers=1)
        f*=H
        if extra:f[sl]*=Hs
        if j%500==0:
            while psutil.virtual_memory().available<1.18*2**30:time.sleep(8)
        if (j+1)%gap==0 or j==n-1:sample((j+1)*ds)
    stat=np.array(records)
    assert np.max(np.diff(stat[:,1]))<1e-9 and abs(stat[0,1]-mon[2])<1e-9
    result=dict(board=board,tier=tier,live=on,stretch_um=stretch,ds=ds,cap=damping,phase_sign=sign,
        incident=name.relative_to(S).as_posix(),incident_sha=sha(name),source_max_abs_x=max_extent,scale=scale,
        mesh=h,nx=len(X),ny=len(Y),start_um=start,initial_reprojection_db=agreement,
        duration_um=n*ds,at_terminal=False,seconds=time.monotonic()-t0,updated=utc(),native=False)
    if pilot:
        p=OUT/board/f'exit_{board}_C_blank_BC_STBC_24.5_20.json'
        t=jread(p);ref=S/t['path']/'out.fld'
        assert t['incident_sha']==sha(name) and t['result_sha']==sha(ref)
        rx,ry,g,sz=read_field(ref)
        assert max(abs(rx-x0))<1e-10 and max(abs(ry-y0))<1e-10 and abs(sz-start-20)<.01
        result.update(phasefree_L2=phasefree(f[iy,ix],g),unchanged_L2=phasefree(u,g),comparison_sha=sha(ref))
    return result,stat
def pilot():
    data=[]
    for board in BOARDS:
        for sign in [1,-1]:
            r,a=solve(board,'C',False,21.,1.,.12,sign,True)
            data.append(r)
            print(board,sign,r['phasefree_L2'],r['unchanged_L2'],r['initial_reprojection_db'],flush=True)
            cwrite(FOLDER/'handoff.csv',data)
    return data
 


def options():
    for tier in ['C','M']:
        for stretch,step,amp in [(21.,1.,.12),(35.,1.,.12),(35.,.5,.12),(35.,1.,.06)]:
            for b in BOARDS:
                for active in [False,True]:
                    yield b,tier,active,stretch,step,amp

def controls():
    rr=cread(FOLDER/'handoff.csv')
    assert len(rr)==4
    for row in rr:
        e=float(row['phasefree_L2']);v=float(row['unchanged_L2'])
        if row['phase_sign']=='1':assert e<.001 and e<v*.05
        else:assert e>v*1.5
def run(two=False,strict=False):
    from branch_audit import temporal
    controls()
    Q.mkdir(exist_ok=True,parents=True)
    psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS if os.name=='nt' else 5)
    todo=list(options())
    jwrite(Q/'plan.json',todo)
    code=sha(Path(__file__))
    done=0;rows=[];paired=[];allfiles={};pending=0
    for b,t,a,s,d,c in todo:
        key=f'{b}_{t}_'+('active' if a else 'blank')+f'_{s}_{d}_{c}'
        file=FOLDER/(key+'.json');stored=file.with_suffix('.npz')
        if file.exists():
            r=jread(file)
            assert r['code']==code and r['record_hash']==sha(stored) and r['incident_sha']==sha(S/r['incident'])
        elif two:
            if not any(q['board']==b and q['tier']==t for q in cread(D/'incident'/'high_risk_controls.csv')):
                pending+=1;continue
            while True:
                avail=psutil.virtual_memory().available/2**30;busy=psutil.cpu_percent(.35)
                disk=shutil.disk_usage(S).free/2**30
                with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),busy,avail,disk,done,len(todo),key])
                if (Q/'stop').exists():return
                if avail>1.59 and busy<86.5 and disk>20 and not (Q/'pause').exists():break
                time.sleep(14)
            jwrite(Q/'checkpoint.json',dict(completed=done,active=[key],utc=utc(),failed=[],total=len(todo)))
            r,stat=solve(b,t,a,s,d,c)
            np.savez_compressed(stored,time_um=stat[:,0],remaining=stat[:,1],fund=stat[:,2],oddX=stat[:,3],oddY=stat[:,4],three=stat[:,5])
            r.update(key=key,code=code,record_hash=sha(stored));jwrite(file,r)
        else:continue
        rows.append(r);done+=1
        if not a:blank=r;continue
        with np.load(stored) as f,np.load(FOLDER/(blank['key']+'.npz')) as g:
            assert blank['board']==b and blank['tier']==t and not blank['live'] and np.array_equal(f['time_um'],g['time_um'])
            on=f['three'];off=g['three'];z=(f['time_um']+r['start_um']-jread(D/BOARDS[b]/'C/projection.json')['peel_um'])*.001
            v=temporal(z,on,off)
            paired.append(dict(board=b,tier=t,stretch=s,ds=d,damping=c,key=key,blank_key=blank['key'],
                at_start_db=db(on[0]),at_end_db=db(on[-1]),blank_end_db=db(off[-1]),
                end_window_db=db(f['remaining'][-1]),blank_window_db=db(g['remaining'][-1]),**v))
            print(utc(),key,round(r['seconds'],1),np.round([v['blank_peak_db'],v['on_peak_db'],db(on[-1]),db(off[-1])],3),flush=True)
        if two:
            cwrite(FOLDER/'results.csv',paired)
            jwrite(Q/'checkpoint.json',dict(completed=done,active=[],utc=utc(),failed=[],total=len(todo)))
    if paired:cwrite(FOLDER/'results.csv',paired)
    if strict:assert len(todo)==done
    return paired
if __name__=='__main__':
    FOLDER.mkdir(parents=True,exist_ok=True)
    if '--pilot' in sys.argv:pilot()
    else:run('--run' in sys.argv,'--final' in sys.argv)

