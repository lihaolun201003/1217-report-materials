"""Exact station derivative of isolated route projection and suffix in their carrier-removed frames."""
from angle_history import sequence,evaluate_positions,root,np
def derivatives(engine,route,values,role):
    z=engine.z
    total,seq=sequence(route,role=='back')
    s=(total-values if role=='back' else values)+100.
    offsets=np.r_[0.,np.cumsum([v[0] for v in seq])]
    which=np.searchsorted(offsets[1:-1],s,side='right')
    assert min(which)>0 and max(which)<len(seq)-1
    if role=='source':
        prefix=z.start.astype(complex)
        result=np.empty((len(s),3),complex)
        order=range(max(which)+1)
    else:
        suffix=z.modes.astype(complex)
        result=np.empty((len(s),3,3),complex)
        order=range(len(seq)-1,min(which)-1,-1)
    derivative=np.empty_like(result)
    for j in order:
        L,kx,ky=seq[j]
        key,(a,b)=z.transform(kx,ky)
        spectrum,V,W=z.get(key)
        w=root(spectrum,z.B)
        phase=np.exp(1j*w*L)
        selected=which==j
        if role=='source':
            core=W@prefix[a]
            if selected.any():
                projection=((z.modes@V[b,:])*core[None,:]).T
                delta=s[selected]-offsets[j]
                result[selected]=evaluate_positions(delta,w,projection)
                derivative[selected]=evaluate_positions(delta,w,1j*w[:,None]*projection)
            prefix=(V@(phase*core))[b]
        else:
            U=suffix@V[b,:]
            if selected.any():
                core=W@z.modes.T[a,:]
                coeff=U.T[:,:,None]*core[:,None,:]
                delta=offsets[j+1]-s[selected]
                result[selected]=evaluate_positions(delta,w,coeff)
                derivative[selected]=evaluate_positions(delta,w,-1j*w[:,None,None]*coeff)
            suffix=((U*phase[None,:])@W)[:,b]
    size=np.linalg.norm(result,axis=1) if role=='source' else np.linalg.norm(result,2,axis=(1,2))
    assert np.max(size)<1.00001
    assert role in ('source','out')
    return result,derivative
