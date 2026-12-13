"""One-way scalar square-root sensitivity with exactly the same transverse basis.

For a section eigenvalue u of H, the paraxial envelope evolves with u.
Solving (B + q)^2 = B^2 + 2 B u for the forward branch gives q below. This
does not model backward scattering, boundary matching of backward waves, or
the vector Maxwell terms. As in the paraxial experiment the entire field
continues at every join. Only eigenvalues change, never the mode matrices.
"""
from sem import *
import sem as base

@dataclass(frozen=True)
class ForwardConfig(Variant):
    """Uses identical transverse operators. Longitudinal results have a separate hash."""

CONFIGS=dict(base.CONFIGS)
for n in (24,28,32):
    name=str(n)+'w'
    CONFIGS['h'+name]=ForwardConfig(**asdict(CONFIGS['s'+name]))
def root(w,B):
    z=w/B
    q=2*w/(1.+np.sqrt(1.+2*z))
    assert np.max(abs(q*(1.+q/(2*B))-w))<2.e-12
    assert np.min(q.imag)>-1.e-11
    return q
class ForwardSolver(base.Solver):
    def __init__(self,c,*args,**kwargs):
        super().__init__(c,*args,**kwargs)
        assert isinstance(c,ForwardConfig)
        self.beta=root(self.beta,self.B)
        b=self.beta
        self.info.update(beta0=b[0],beta1=b[1],beat_um=2*np.pi/(b[0]-b[1]),
             equivalent_neff0=(self.B+b[0])/self.k0,equivalent_neff1=(self.B+b[1])/self.k0)
    def get(self,k):
        # base.get() caches eigenvectors and unaltered paraxial eigenvalues.
        w,V,W=super().get(k)
        return root(w,self.B),V,W
def Solver(c,*args,**kwargs):
    engine=ForwardSolver if isinstance(c,ForwardConfig) else base.Solver
    return engine(c,*args,**kwargs)

