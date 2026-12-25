"""Discovery only. Check every reconstructed weight with integer arithmetic."""
import json
import math
from fractions import Fraction

import numpy as np
from scipy.sparse import csc_matrix
import highspy as hp
from flint import fmpz_mat


class LinearSystem:
    def __init__(self,A):
        self.A=A
        self.m=len(A)
        self.n=len(A[0])
        self.ix=np.arange(self.m,dtype=np.int32)
        H=self.H=hp.Highs()
        H.setOptionValue("output_flag",False)
        H.setOptionValue("threads",1)
        H.setOptionValue("solver","simplex")
        H.setOptionValue("presolve","off")
        H.setOptionValue("simplex_strategy",1)
        H.setOptionValue("primal_feasibility_tolerance",1.e-9)
        H.setOptionValue("dual_feasibility_tolerance",1.e-9)
        z=np.zeros(self.m)
        H.addRows(self.m,z,z,0,[],[],[])
        mat=np.asarray(A,dtype=np.float64)
        G=csc_matrix(mat)
        H.addCols(self.n,np.zeros(self.n),np.zeros(self.n),np.full(self.n,hp.kHighsInf),
                  len(G.data),G.indptr,G.indices,G.data)
        self.columns=np.asarray(mat.T,dtype=np.int64).tolist()
        self.basis=None
        self.last=None

    def base(self,idx):
        if self.basis!=idx:
            self.last=fmpz_mat([self.columns[t] for t in idx]).transpose()
            self.basis=idx
        return self.last

    def solve(self,y):
        assert y[0]>0 and len(y)==self.m
        H=self.H
        y0=np.array([v/y[0] for v in y])
        H.changeRowsBounds(self.m,self.ix,y0,y0)
        H.run()
        if H.getModelStatus()==hp.HighsModelStatus.kOptimal:
            status,basic=H.getBasicVariables()
            if status==hp.HighsStatus.kOk and np.min(basic)>=0:
                idx=basic.tolist()
                B=self.base(idx)
                X=B.solve(fmpz_mat(self.m,1,y))
                v=X.entries()
                if min(v)>=0:
                    q=math.lcm(*(int(t.q) for t in v))
                    den=q*y[0]
                    w=[(i,int(t*q)) for i,t in zip(idx,v) if t]
                    assert sum(self.A[0][i]*b for i,b in w)==den
                    assert all(sum(row[i]*b for i,b in w)==t*q for row,t in zip(self.A,y))
                    return json.dumps((den,w),separators=(',',':'))+'\n'
        if H.getModelStatus()==hp.HighsModelStatus.kInfeasible:
            return None
        from generate import solve
        return solve(self.A,[Fraction(t,y[0]) for t in y],self.n)
