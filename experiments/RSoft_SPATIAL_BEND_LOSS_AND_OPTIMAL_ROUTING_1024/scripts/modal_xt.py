"""Conditional three-scalar-mode directional coupler diagnostics for actual straight sections.
A separate odd-mode block avoids extending fundamental-only assumptions.
It is not a full-wave result. No prediction of the actual incident odd fraction.
"""
from neighbours import *
from field import basis,Config
from scipy.signal import fftconvolve
from scipy.special import k0
from scipy import sparse
from scipy.sparse.linalg import eigsh
from functools import lru_cache

WORK=X/'modal'
GRIDS=[(.5,35.),(.35,35.),(.25,35.),(.25,49.),(.175,35.)]
class Green:
    def __init__(self,h,half,**material):
        cfg=Config(dx=h,half=half,**material)
        x,n2,psi,_,_,data=basis(cfg)
        self.k=2*math.pi/cfg.wave
        self.nu=self.k**2*(cfg.ni**2-cfg.no**2)
        self.gamma=self.k*np.sqrt(2*cfg.no*(np.array(data['neff'])-cfg.no))
        self.beta=np.hypot(self.k*cfg.no,self.gamma)
        m=np.flatnonzero(abs(x)<cfg.core/2-1e-7);N=len(m)
        assert abs(N*h-cfg.core)<1.e-6
        win=psi[:,m[0]:m[-1]+1,m[0]:m[-1]+1]
        self.auto=np.array([fftconvolve(a,b[::-1,::-1],mode='full') for a,b in
                      [(win[0],win[0]),(win[1],win[1]),(win[1],win[2]),(win[2],win[2])]])
        scale=self.nu**2*h*h/(4*math.pi*self.beta)
        self.auto[0]*=scale[0];self.auto[1:]*=scale[1]
        dx=np.arange(1-N,N)*h
        self.X,self.Y=np.meshgrid(dx,dx)
        self.h=h;self.half=half;self.residual=data['eigen_residual']
    def evaluate(self,dx,dy):
        r=np.hypot(self.X-dx,self.Y-dy)
        assert np.min(r)>0
        kernel=k0(self.gamma[:,None,None]*r)
        a=np.sum(kernel[0]*self.auto[0])
        b,c,d=np.sum(kernel[1]*self.auto[1:],axis=(1,2))
        M=np.array([[b,c],[c,d]])
        kmax=np.linalg.norm(M,ord=2)
        return dict(dx_um=dx,dy_um=dy,grid_um=self.h,half_um=self.half,gamma0_um_inv=self.gamma[0],gammaOdd_um_inv=self.gamma[1],
           beta0_um_inv=self.beta[0],betaOdd_um_inv=self.beta[1],k0_um_inv=a,kxx_um_inv=b,kxy_um_inv=c,kyy_um_inv=d,
           kmax_odd_um_inv=kmax,residual=self.residual)

def direct_double(h,half,separation,core=7.,no=1.5,ni=1.5065,wave=1.31):
    """No coupling approximation: solve a scalar finite-difference double guide
    in four reflection sectors. Compare beta splitting with the integral.
    """
    x=(np.arange(round(half/h))+.5)*h
    y=(np.arange(round((half+separation/2)/h))+.5)*h
    k=2*math.pi/wave;B=k*no
    area=lambda s:np.clip((core/2+.5*h-np.abs(s))/h,0.,1.)
    V=k*k*(ni**2-no**2)*np.outer(area(y-separation/2),area(x))
    def diff(n,side):
        v=np.full(n,-2.);v[0]+=side;v[-1]-=1
        return sparse.diags([1.,v,1.],[-1,0,1],shape=(n,n),format='csr')/h**2
    vals={};err=0.
    for px in (1,-1):
        for py in (1,-1):
            H=sparse.kronsum(diff(len(x),px),diff(len(y),py),format='csr')+sparse.diags(V.ravel(),format='csr')
            m=3 if px==1 else 2
            z,w=eigsh(H,m,sigma=k*k*(1.5065**2-1.5**2)*1.02,which='LM',tol=1.e-11,
                    v0=np.random.default_rng(1101).standard_normal(H.shape[0]))
            err=max(err,np.max(np.linalg.norm(H@w-w*z,axis=0)))
            assert z[0]<0 and z[1]>0 and err<1.e-7,(separation,z,px,py)
            vals[px,py]=np.sqrt(z[1:][::-1]+B**2)
    f,y=(vals[1,1]-vals[1,-1])/2.
    x,=(vals[-1,1]-vals[-1,-1])/2.
    return dict(grid_um=h,half_um=half,separation_um=separation,direct0=f,direct_x=x,direct_y=y,residual=err)
def material():
    WORK.mkdir(exist_ok=True,parents=True)
    src={float(a['center_spacing_um']):a for a in cread(V/'L_interlayer_proximity/parallel_coupling_v2.csv')
                 if abs(float(a['dx_um']))<1e-8}
    rows=[];direct=[]
    scratch=S/'modal_xt';scratch.mkdir(exist_ok=True,parents=True)
    for h,box in GRIDS:
        e=Green(h,box)
        for sep in [10.,12.,15.,20.,25.,30.,40.,45.,48.,50.,52.,55.,60.,65.,70.,75.,80.,85.,90.,95.,100.]:
            a=e.evaluate(0.,sep)
            prior=src.get(sep)
            if prior:
                old=float(prior['scalar_kappa_um_inv'])
                a.update(prior_fund_um_inv=old,prior_fund_relative_err=a['k0_um_inv']/old-1.,native_fund_um_inv=prior['native_kappa_um_inv'])
            rows.append(a)
            if (h,box) not in [(.5,35.),(.25,35.),(.25,49.),(.175,35.)] or sep not in ([50.] if h==.175 or box>40 else [20.,30.,40.,50.,60.]):continue
            f=scratch/f'{h}_{box}_{sep}.json'; key=uid([h,box,sep,'direct-v1'])
            if f.exists():r=jread(f);assert r['key']==key
            else:
                r=direct_double(h,box,sep);r['key']=key
                jwrite(f,r)
            for i,col in [('0','k0_um_inv'),('x','kxx_um_inv'),('y','kyy_um_inv')]:
                v=abs(r['direct'+('_' if i!='0' else '')+i])
                rel=v/abs(a[col])-1
                direct.append(dict(mode=i,**r,green_abs=abs(a[col]),split_abs=v,relative_split_minus_green=rel,
                           resolved=bool(v>max(2.e-12,10*r['residual']/e.beta.min()))))
            print(h,box,sep,a['k0_um_inv'],a['kyy_um_inv'],r['direct_y'],rel,flush=True)
        cwrite(WORK/'green_checks.csv',rows)
        cwrite(WORK/'double_core_validation.csv',direct)

def segments(tag):
    # Geometry already clipped to actual overlapping straight sections.
    with gzip.open(S/'pairs'/tag/'events.csv.gz','rt') as f:
        for a in csv.DictReader(f):
            L=float(a['overlap_mm'])
            if L<=1e-8 or float(a['directed_angle_deg'])>=1e-6 or float(a['hi_um'])>.10000001*1e3:continue
            if a['kind_i']!='flat' or a['kind_j']!='flat':continue
            P,Q=[np.array([float(a[u+i]) for u in 'xyz']) for i in ['1','2']]
            d=(P-Q)*1000
            dx=np.linalg.norm(d[:2]);dy=abs(d[2]);sep=np.linalg.norm(d)
            assert abs(sep-float(a['hi_um']))<.001 and 49.999-1e-6<sep<=100.00001
            yield dict(board=tag,i=int(a['i']),j=int(a['j']),part_i=int(a['part_i']),part_j=int(a['part_j']),length_mm=L,
                       gap_um=sep,dx_um=dx,dy_um=dy)
def couple(tags):
    bank={tag:list(segments(tag)) for tag in tags};values=defaultdict(list)
    for h,half in GRIDS:
        e=Green(h,half)
        for tag,cases in bank.items():
            for m,q in enumerate(cases):
                values[tag,m].append(e.evaluate(q['dx_um'],q['dy_um']))
    for tag,evt in bank.items():
        n=1024;meas=[];A=np.zeros((3,n,n));mask=np.zeros((n,n),bool);rows=[]
        for j,q in enumerate(evt):
            seq=values[tag,j]
            c=seq[3]
            assert c['grid_um']==.25 and c['half_um']==49.
            L=q['length_mm']*1000
            amp0=c['k0_um_inv']*L;odd=c['kmax_odd_um_inv']*L
            lo=min(v['kmax_odd_um_inv'] for v in seq)*L
            upper=max(v['kmax_odd_um_inv'] for v in seq)*L
            P0=math.sin(amp0)**2;P1=math.sin(odd)**2
            r=dict(**q,**{k:v for k,v in c.items() if k not in q},p0=P0,pOdd=P1,fund_db=db(P0),odd_db=db(P1),
                  odd_min_grid_db=db(math.sin(lo)**2),odd_max_grid_db=db(math.sin(upper)**2),
                  odd_1pct_db=db(.99*P0+.01*P1),odd_5pct_db=db(.95*P0+.05*P1))
            rows.append(r)
            i=q['i']-1;k=q['j']-1
            A[:,i,k]+=[amp0,odd,upper];A[:,k,i]=A[:,i,k]
            mask[i,k]=mask[k,i]=True
            meas.extend({**q,**v} for v in seq)
        assert mask.any() and A.max()<math.pi/2
        P=np.where(mask,np.sin(A)**2,np.nan)
        np.savez_compressed(WORK/(tag+'_parallel.npz'),mask=mask,fund_power=P[0],odd_worst_axis_power=P[1],
                        odd_grid_high_power=P[2],one_percent_odd=.99*P[0]+.01*P[1],five_percent_odd=.95*P[0]+.05*P[1])
        cwrite(WORK/(tag+'_sections.csv'),sorted(rows,key=lambda a:-a['pOdd']))
        cwrite(WORK/(tag+'_grid.csv'),meas)
        summary=[]
        for frac in [0,.001,.01,.05,.1,1.]:
            pa=(1-frac)*P[0]+frac*P[1]
            ii,kk=np.unravel_index(np.nanargmax(pa),pa.shape)
            inbound=np.where(mask.any(axis=0),np.nansum(pa,axis=0),np.nan)
            summary.append(dict(board=tag,assumed_odd_power_fraction=frac,directed_with_sections=int(mask.sum()),
                max_pair_db=db(np.nanmax(pa)),i=ii+1,j=kk+1,max_partial_inbound_db=db(np.nanmax(inbound)),
                victim=int(np.nanargmax(inbound))+1,complete_board_native=False))
        cwrite(WORK/(tag+'_scenarios.csv'),summary)
        print(tag,'pairs',mask.sum(),'max pair fundamental, 1%, odd',*[round(r['max_pair_db'],4) for r in [summary[0],summary[2],summary[-1]]],flush=True)
if __name__=='__main__':
    if '--physics' in sys.argv:material()
    else:couple(sys.argv[1:] or ['Z1778','Z2177'])

