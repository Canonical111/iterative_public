"""Optional LP acceleration. Keep the basis as new violating rows enter.
Nothing returned here is used in a bound until the Arb tests pass.
"""
import numpy as np
from scipy.sparse import csr_matrix
try:
    from scipy.optimize._highspy._core import _Highs,HighsModelStatus,HighsStatus
except ImportError:
    from highspy import Highs as _Highs,HighsModelStatus,HighsStatus

class Warm:
    def __init__(self,c,D,scale,low,lb,options):
        h=self.h=_Highs()
        self.n=len(c);self.D=D
        for k,v in dict(output_flag=False,threads=1,parallel='off',solver='simplex',
                        primal_feasibility_tolerance=options.get("tol",1.e-9),dual_feasibility_tolerance=options.get("tol",1.e-9),
                        simplex_iteration_limit=int(options.get('maxiter',9000))).items():
            assert h.setOptionValue(k,v)==HighsStatus.kOk
        lo=np.zeros(len(c));lo[:D]=-scale
        hi=np.full(len(c),np.inf);hi[:D]=scale
        assert h.addCols(len(c),c,lo,hi,0,np.zeros(len(c)+1,np.int32),np.empty(0,np.int32),np.empty(0))==HighsStatus.kOk
        self.rows(low,lb)
    def rows(self,L,b):
        if not len(L):return
        M=csr_matrix(L)
        r=self.h.addRows(len(L),b,np.full(len(L),np.inf),M.nnz,M.indptr,M.indices,M.data)
        if r==HighsStatus.kError:raise ArithmeticError('invalid LP rows')
    def solve(self,F,rhs):
        h=self.h
        self.rows(F,rhs)
        if h.run()==HighsStatus.kError or h.getModelStatus()!=HighsModelStatus.kOptimal:return None
        return np.array(h.getSolution().col_value[:self.D]),h.getObjectiveValue()

