"""Scientific read-out of the selected native CPU controls and their historical matches."""
from paths_xt import *
from fields import wave
from cpu_checks import LABELS,RUN,P8
from numpy.linalg import norm
from scipy.interpolate import RegularGridInterpolator
from functools import lru_cache
HASH=sha(Path(__file__).read_bytes()+(CODE/'fields.py').read_bytes())
def modal(r):
    v=r[[1,3,4]]
    return np.sqrt(v/v.sum())*np.exp(1j*np.deg2rad(r[5:8]-r[5]))
def curve(ax,z):
    k=ax['kappa_um_inv'];a=ax['theta_rad'];u=z-ax['z0']
    if abs(k)<1e-15:return ax['x0']+u*np.tan(a),ax['y'],a
    phi=np.arcsin(np.sin(a)+k*u)
    return ax['x0']+(np.cos(a)-np.cos(phi))/k,ax['y'],phi
def receive(fdata,m,bases,label,aligned=False):
    z=float(fdata.split(b'\n',3)[2].split()[3])
    x,y,G=wave(fdata)
    if label.startswith('G4'):
        dx,dy,t=curve(m['axes'][1],z)
        sx,sy=np.tan(t),0.
        require(abs(z-m['z_length_um'])<=m['dz']+.02,'G4 axial end')
    elif label.startswith('741'):
        pts=np.asarray(m['points']);dx,dy=pts[-1,:2]
        sx,sy=(pts[-1,:2]-pts[-2,:2])/(pts[-1,2]-pts[-2,2])
        require(abs(z-m['L'])<.02,'741 axial end')
    else:
        dx,dy=m['dx'],m['dy'];sx=sy=0.
        require(abs(z-m['L'])<.02,'parallel axial end')
    X,Y=np.meshgrid(x-dx,y-dy)
    ca=1/np.sqrt(1+sx*sx+sy*sy)
    dproj=(sx*X+sy*Y)*ca
    if label.startswith('741') or aligned:
        d=(sx*X+sy*Y)*(1-ca)/(sx*sx+sy*sy) if sx*sx+sy*sy>1e-16 else 0
        X=X-sx*d;Y=Y-sy*d
    area=(x[1]-x[0])*(y[1]-y[0])
    W=np.column_stack([fn((Y,X)).ravel() for fn in bases])*np.sqrt(area)
    gram=W.conj().T@W
    require(np.min(np.linalg.eigvalsh(gram))>.70,'mode support')
    Q,_=np.linalg.qr(W,mode='reduced')
    nref=1.503 if label.startswith('741') else 1.50325
    c=Q.conj().T@(G*np.exp(-1j*(2*np.pi*nref/1.31)*dproj)).ravel()*np.sqrt(area)
    return abs(c)**2, z, norm(G)**2*area
def readbeam(path,label,live,legacy=False):
    files={}
    j=json.loads(tracked(path/'task.json',files))
    require(j['state']=='COMPLETED' and j['rc']==0,'BeamPROP failed')
    def get(name):return tracked(path/name,files,(j['outputs'] if name.startswith('out.') else j['inputs'])[name])
    if legacy:
        m=json.loads(get('experiment.json' if label.startswith('G4') else 'meta.json'))
    else:m=json.loads(get('meta.json'))
    raw=get('out.mon').split(b'\n',5)
    width=8 if label.startswith('G4') else 14
    require(raw[2].count(b'FILE_POWER')==6,'monitor channels')
    r=np.fromstring(raw[-1],sep=' ').reshape(-1,width)
    require(np.isfinite(r).all() and np.all(np.diff(r[:,0])>0),'ordered samples')
    bases=[]
    for i in range(3):
        x,y,g=wave(get('basis%d.dat'%i))
        bases.append(RegularGridInterpolator((y,x),g.real,bounds_error=False,fill_value=0.))
    data=get('out.fld');qr,Z,win=receive(data,m,bases,label)
    require(abs(r[-1,0]-Z)<m['dz']+.02,'axial plane')
    pin=r[0,[1,3,4]].sum()
    seam=0.;seam_db=0.;input_odd=(r[0,3]+r[0,4])/pin
    if label.startswith('G4'):
        require(m['pair']==live and m['alignment']==1 and m['mode']==0,'G4 arm direction')
        scale=1/pin;ok=(r[0,1]/r[0,2]>.997)
        y=r[:,5:8];tail=10.
        board='G4';src=m['incident'];dst=m['neighbor'];kind='curved_crossing';launch='fundamental'
        h=m['dx'];tier=m['variant'];L=m['z_length_um']
    elif label.startswith('741'):
        e=m['entry'];get('incident.fld')
        require(e['sha']==j['inputs']['incident.fld'],'incident source')
        ref=REAL/'arc741'/(m['tag']+'_C_prefix')/'pre'
        s=json.loads(tracked(ref/'task.json',files))
        # Only the previous end plane is needed for phase continuity.
        last=tracked(ref/'out.mon',files,s['outputs']['out.mon']).splitlines()[-1]
        prior=np.fromstring(last,sep=' ')
        scale=e['total']/r[0,2]/e['input_guided']
        seam_db=abs(db(pin*e['total']/r[0,2]/e['guided']))
        seam=norm(modal(prior)-modal(r[0]))
        ok=seam_db<=.005 and seam<.01
        y=r[:,8:11];tail=min(25.,m['L']*.1);board=m['tag'];src=741;dst=713
        kind='ramp_curve';launch='prefix';h=m['h'];tier=m['tier'];L=m['L']
    else:
        require(m['live']==live and m['source_sha']==j['inputs']['incident.dat'],'source')
        scale=1/r[0,3 if m['input']=='X' else 4];ok=.98<1/scale/r[0,2]<1.02
        y=r[:,8:11];tail=25.;board='Z1778' if label.startswith('178') else 'coupon'
        src,dst=(178,391) if label.startswith('178') else (None,None)
        kind='offset_parallel' if label.startswith('178') else 'same_layer'
        launch=m['input'];h=m['h'];tier=m['tier'];L=m['L']
    p=scale*y.sum(axis=1);cut=r[:,0]>=r[-1,0]-tail
    check=dict(label=label,board=board,source=src,receiver=dst,kind=kind,launch=launch,tier=tier,h=h,dz=m['dz'],
      L_um=L,live=live,z=Z,incident=pin,odd_fraction=input_odd,scale=scale,launch_ok=bool(ok),seam_db=seam_db,seam_l2=seam,
      window=win,detected=y[-1].sum(),terminal_power=p[-1],fund_power=y[-1,0]*scale,qr_power=qr.sum()*scale,
      tail_max=max(p[cut]),tail_span=np.ptp(p[cut]),profile_peak=p.max(),tail_span_db=np.ptp(dba(p[cut])) if min(p[cut])>0 else None,
      mon_sha=j['outputs']['out.mon'],field_sha=j['outputs']['out.fld'],ref=rel(path))
    return check,files
def beam_pair(label,paths=None):
    dest=CACHE/(label+'.beam.json')
    if dest.exists() and (j:=obj(dest))['hash']==HASH and quick_check(j['files']):return j
    data=[];files={}
    for live in [False,True]:
        p=paths[int(live)] if paths else RUN/(label+('_on' if live else '_off'))
        measure,refs=readbeam(p,label,live,bool(paths));data.append(measure);files.update(refs)
    b,a=data
    for k in ['label','board','source','receiver','h','dz','L_um','z','launch','kind']:require(a[k]==b[k],k)
    signal=a['terminal_power'];alt=a['qr_power']
    blank=max(b['terminal_power'],b['qr_power'])
    noise=max(a['tail_span'],b['tail_max'],b['tail_span'],blank)
    margin=db(signal/noise);gap=db(signal/blank);fit=db(alt/signal)
    verified=a['launch_ok'] and b['launch_ok']
    valid=verified and margin is not None and margin>=10 and fit is not None and abs(fit)<=1 and a['tail_span_db'] is not None and a['tail_span_db']<=1
    pair={k:a[k] for k in ['label','board','source','receiver','kind','launch','tier','h','dz','L_um','z','odd_fraction','seam_db','seam_l2','tail_span_db','terminal_power']}
    pair.update(active_db=db(signal),fund_db=db(a['fund_power']),blank_db=db(b['terminal_power']),blank_qr_db=db(b['qr_power']),
        qr_db=db(alt),blank_margin_db=gap,margin_db=margin,observed_floor_db=db(noise),path_margin_db=db(signal/b['profile_peak']),
        delta_qr_db=fit,launch_valid=verified,local_screen=valid)
    r=dict(files=files,hash=HASH,pair=pair,individual=data)
    save(dest,r)
    return r
def fem(d,L):
    """SVD between flux-orthogonal left/right subspaces. Does not need a
    polarization gauge. Display floor alone is not the complete uncertainty."""
    dest=CACHE/(d.name+'.fem.json')
    if dest.exists() and (v:=obj(dest))['hash']==HASH and quick_check(v['files']):return v
    files={};j=json.loads(tracked(d/'task.json',files))
    require(j['state']=='COMPLETED' and j['rc']==0,'native FEM')
    def get(n):return tracked(d/n,files,j['outputs'][n])
    meta=json.loads(tracked(d/'meta.json',files));dx=meta['dx_um'];dy=meta['dy_um']
    require(abs(L-meta['length_um'])<1e-5,'matching segment')
    tracked(d/'design.ind',files,meta['design_sha256'])
    n=np.loadtxt(io.BytesIO(get('out.nef')))[:,1]
    require(len(n)==12 and n.min()>1.5 and n[3]>1.502>n[4],'vector families')
    k=2*np.pi/1.31;out=[]
    for label,ids in [('fund',np.arange(4)),('odd',np.arange(4,12))]:
        E=[];H=[];diff=0.
        for i in ids:
            vals=[]
            for t in ('ex','ey','hx','hy','sz'):
                x,y,z=wave(get('out_%s.m%02d'%(t,i)))
                require(np.max(abs(z.imag))<1e-12,'real lossless mode')
                vals.append(z.real)
            ex,ey,hx,hy,sz=vals
            P=ex*hy-ey*hx;diff=max(diff,norm(sz-P)/norm(sz))
            E.append(np.array([ex,ey])/np.sqrt(P.sum()));H.append(np.array([hy,-hx])/np.sqrt(P.sum()))
        require(diff<1.e-4,'sz check')
        E=np.array(E);H=np.array(H)
        def metric(w):
            S=(E*w).reshape(len(ids),-1)@H.reshape(len(ids),-1).T
            return (S+S.T)/2
        delta=dx*x[None,:]+dy*y[:,None]
        g,A=np.linalg.eigh(metric(1.));T=(A/np.sqrt(g))@A.T
        vals,R=np.linalg.eigh(T@metric((delta< -1e-8)+.5*(abs(delta)<=1e-8))@T)
        mid=len(ids)//2;sep=max(vals[mid-1],1.-vals[mid]);gram=max(abs(g-1))
        require(gram<.01 and sep<.01,'site orthogonalization')
        S=R[:,mid:];Q=R[:,:mid];phase=np.exp(1j*k*L*(n[ids]-n[ids].mean()))
        matrix=Q.T@(phase[:,None]*S)
        singular=np.linalg.svd(matrix,compute_uv=False)
        peak=singular[0];floor=.5e-9*L*k
        ratio=db((peak/floor)**2)
        good=ratio is not None and ratio>=10
        out.append(dict(case_name=d.name,board=meta['board'],source=meta['source'],receiver=meta['receiver'],h=meta['grid_um'],
            pad_um=meta['pad_um'],L_um=L,dx=dx,dy=dy,band=label,n_modes=len(ids),gram_error=gram,separation_error=sep,sz_error=diff,
            sv=json.dumps(singular.tolist()),nominal_db=db(peak**2),display_floor_db=db(floor**2),margin_db=ratio,display_gate=good,
            conditional_best_db=db(peak**2) if good else None,reference=rel(d)))
    r=dict(files=files,hash=HASH,rows=out);save(dest,r);return r
def collect(complete=False):
    results=[]
    for label in LABELS[:-1]:
        if all((RUN/f'{label}_{u}/task.json').exists() and obj(RUN/f'{label}_{u}/task.json')['state']=='COMPLETED' for u in ('off','on')):
            results.append(beam_pair(label))
        else:require(not complete,'pending '+label)
    for label,prefix in [('G4_581_aT','sa_t'),('G4_581_bM','sb_m')]:
        results.append(beam_pair(label,[P8/f'jobs/{prefix}{i}' for i in [0,1]]))
    results.append(beam_pair('178_matchedM',[COUPLE/'bpm'/f'run_pair178_-4.36515_50_M_Y_6750_{role}'for role in ('off','on')]))
    fems=[]
    for n,L in [('co178MW',6750.),('co323M',6250.),('co323MW',6250.),('co367M',22610.),('367_window_on',22610.)]:
        d=(RUN if n.startswith('367') else J)/n
        if (d/'task.json').exists() and obj(d/'task.json')['state']=='COMPLETED':
            fems.append(fem(d,L))
        else:require(not complete,'pending '+n)
    return results,fems
if __name__=='__main__':
    aa,bb=collect('--complete' in sys.argv)
    for b in aa:
        z=b['pair'];print(z['label'],' '.join(f'{z[q]:.4f}' for q in ('active_db','blank_db','margin_db','delta_qr_db','seam_db')),z['local_screen'])
    for b in bb:print(b['rows'][1]['case_name'],[r['conditional_best_db'] for r in b['rows']])

