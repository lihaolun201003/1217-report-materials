"""Optional LP warm start via the HiGHS bindings bundled with SciPy 1.15.3.
The bound checker does not trust or depend on this implementation.
"""
import numpy as np
import scipy.optimize._highspy._core as core

class Incremental:
    def __init__(self,c,eq_start,eq_size):
        self.h=core._Highs()
        for key,v in [('output_flag',False),('threads',1),('solver','simplex'),('presolve','off')]:
            assert self.h.setOptionValue(key,v)==core.HighsStatus.kOk
        self.eq=slice(eq_start,eq_start+eq_size)
        self.n=len(c)
        self.live=np.ones(self.n,bool)
        self.m=0
        assert self.h.addCols(self.n,np.array(c,dtype=float),np.zeros(self.n),np.full(self.n,core.kHighsInf),0,
               np.zeros(self.n+1,np.int32),np.empty(0,np.int32),np.empty(0,float))==core.HighsStatus.kOk
    def solve(self,B,rhs,keep):
        if len(rhs)>self.m:
            Q=B[self.m:].tocsr().astype(float)
            lower=np.full(len(rhs),-core.kHighsInf);lower[self.eq]=1.
            assert self.h.addRows(Q.shape[0],lower[self.m:],rhs[self.m:].astype(float),
                  Q.nnz,Q.indptr.astype(np.int32),Q.indices.astype(np.int32),Q.data)==core.HighsStatus.kOk
            self.m=len(rhs)
        live=np.zeros(self.n,bool);live[keep]=True
        js=np.where(live!=self.live)[0].astype(np.int32)
        if len(js)>0:
            assert self.h.changeColsBounds(len(js),js,np.zeros(len(js)),np.where(live[js],core.kHighsInf,0.))==core.HighsStatus.kOk
            self.live=live
        self.h.run()
        status=self.h.getModelStatus()
        if status==core.HighsModelStatus.kInfeasible:return None
        if status!=core.HighsModelStatus.kOptimal:
            raise RuntimeError(self.h.modelStatusToString(status))
        sol=self.h.getSolution()
        assert sol.value_valid and sol.dual_valid
        x=np.asarray(sol.col_value)
        lam=np.asarray(sol.row_dual)
        lam[self.eq]=0.
        assert np.max(B@x-rhs)<1.e-5 and np.min(x)>-1.e-5
        return x,lam
