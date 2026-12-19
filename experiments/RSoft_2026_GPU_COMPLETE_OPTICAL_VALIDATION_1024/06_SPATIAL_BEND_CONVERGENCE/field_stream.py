"""Bounded-memory diagnostics for multi-million point Cartesian laboratory fields.
Read one x-major band at a time in the native RSoft amplitude-phase export order.
"""
from aggregate import *
import numpy as np
from itertools import islice
def header(h):
    h.readline();h.readline()
    Nx,x0,x1,z,kind,*_=h.readline().split();Ny,y0,y1,*_=h.readline().split()
    assert kind==b'OUTPUT_AMP_PHASE_3D'
    x=np.linspace(float(x0),float(x1),int(Nx));y=np.linspace(float(y0),float(y1),int(Ny))
    return x,y,float(z)
def blocks(h,nx,ny):
    chunk=max(1,50000//ny)
    for start in range(0,nx,chunk):
        stop=min(nx,start+chunk)
        data=b''.join(islice(h,stop-start))
        m=np.fromstring(data,dtype=np.float64,sep=' ')
        assert m.size==(stop-start)*ny*2 and np.isfinite(m).all()
        a=m.reshape(stop-start,ny,2)
        field=a[:,:,0]*np.exp(1j*np.deg2rad(a[:,:,1]))
        yield start,stop,field
    assert not h.read().strip()
def crop(path,offset):
    with Path(path).open('rb') as h:
        x,y,z=header(h);x=x-offset
        idx=np.flatnonzero(abs(x)<=24+1e-9);assert len(idx)>8 and np.max(np.diff(idx))==1
        lo,hi=idx[0],idx[-1]+1
        mat=np.empty((len(idx),len(y)),complex)
        full=0.
        for i,j,a in blocks(h,len(x),len(y)):
            full+=np.vdot(a,a).real
            u,v=max(i,lo),min(j,hi)
            if u<v:mat[u-lo:v-lo]=a[u-i:v-i]
        return x[idx],y,mat.T,full*(x[1]-x[0])*(y[1]-y[0]),z
def mirrored(a,b):
    with Path(a).open('rb') as f,Path(b).open('rb') as g:
        x,y,z=header(f);u,v,w=header(g)
        assert np.array_equal(y,v) and abs(w-z)<.02 and np.max(abs(u+x[::-1]))<1.e-7
        arr=np.empty((len(x),len(y)),complex);pa=pb=0.;dot=0j
        for i,j,field in blocks(f,len(x),len(y)):
            arr[i:j]=field
            pa+=np.vdot(field,field).real
        for i,j,field in blocks(g,len(x),len(y)):
            pb+=np.vdot(field,field).real
            dot+=np.vdot(arr[len(x)-j:len(x)-i][::-1,:],field)
        overlap=abs(dot)**2/(pa*pb)
        assert 0<=overlap<=1+1.e-9
        return float(overlap),float(np.angle(dot,deg=True))
def verify():
    from verify_migration import pb
    x=P/'jobs/device_V450_X/out.fld'
    u,v,m,z=pb.read_field(x)
    a,b,c,full,z2=crop(x,0)
    idx=abs(u)<=24+1e-9
    assert np.array_equal(a,u[idx]) and np.array_equal(b,v) and z==z2
    field_error=np.max(abs(c-m[:,idx]))
    full_error=abs(full-np.vdot(m,m).real*(u[1]-u[0])*(v[1]-v[0]))
    assert field_error<1e-12 and full_error<1e-12
    data=[]
    for r in read(P/'vertical_signed.csv'):
        if r['version']!='2020.03' or r['scope']!='fund':continue
        f=S/r['bend_positive']/'out.fld';g=S/r['bend_negative']/'out.fld'
        assert sha(g)==r['bend_field_sha']
        assert sha(f)==load(f.parent/'execution.json')['outputs']['out.fld']
        measured,phi=mirrored(f,g)
        d=abs(measured-val(r,'bend_reflected_field_overlap'))
        assert d<1.e-10
        data.append(dict(id=r['id'],original=r['bend_reflected_field_overlap'],streamed=measured,difference=d,relative_phase_deg=phi,
             path_forward=str(f),path_mirrored=str(g),hash_forward=sha(f),hash_mirrored=sha(g)))
    assert len(data)==5
    folder=Path.cwd()
    assert folder.is_relative_to(P)
    table(folder/'roundtrip.csv',data)
    save(folder/'verified.json',dict(comparison_count=5,sha256=sha(folder/'roundtrip.csv'),
          small_signed_field_error=field_error,integrated_power_error=full_error,max_overlap_difference=max(r['difference'] for r in data)))
def submit():
    from prepare_migration import queue
    d=P/'analysis_cache'/'stream_verify';d.mkdir(exist_ok=True)
    spec=dict(id='bfit_stream_verify',lane='post',cmd=['python','-B','../../field_stream.py','--verify'],
       cwd=d.relative_to(R).as_posix(),expects=['verified.json','roundtrip.csv'],threads=1,ram=190,timeout=1200,
       priority=5.95,deps=['bpm_device_V450_X'])
    queue(P/'61_stream_check.queue.jsonl',[spec])
if __name__=='__main__':
    import sys
    if '--verify' in sys.argv:verify()
    elif '--submit' in sys.argv:submit()
