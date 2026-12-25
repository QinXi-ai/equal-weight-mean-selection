"""Generate sparse exact laws from a linear-programming basis, verifying each.
Not needed for the independent stdlib replay. All targets are rational.
"""
import itertools
from functools import lru_cache
import math
from fractions import Fraction as R
import numpy as np
import highspy as hp
from gmpy2 import mpq
from scipy.sparse import csc_matrix

@lru_cache(32)
def model(A):
    H=hp.Highs()
    H.setOptionValue("output_flag",False)
    H.setOptionValue("threads",1)
    H.setOptionValue("presolve","off")
    H.setOptionValue("solver","simplex")
    H.setOptionValue("primal_feasibility_tolerance",1.e-9)
    H.setOptionValue("dual_feasibility_tolerance",1.e-9)
    H.setOptionValue("simplex_strategy",1)
    z=np.zeros(len(A))
    H.addRows(len(A),z,z,0,[],[],[])
    F=csc_matrix(np.array(A,dtype=np.float64))
    h=F.shape[1]
    H.addCols(h,np.zeros(h),np.zeros(h),np.full(h,hp.kHighsInf),len(F.data),F.indptr,F.indices,F.data)
    return H,F
def solve_rect(B,Y):
    # Exact Gaussian elimination over columns found numerically. No invertibility assumption.
    m=len(Y)
    if m==0: return []
    n=len(B[0])
    C=[[mpq(x) for x in row]+[mpq(y.numerator,y.denominator)]for row,y in zip(B,Y)]
    for i in range(n):
        pivot=next((j for j in range(i,m) if C[j][i]),None)
        if pivot is None:return None
        C[i],C[pivot]=C[pivot],C[i]
        f=C[i][i]
        C[i][i:]=[v/f for v in C[i][i:]]
        for j in range(i+1,m):
            f=C[j][i]
            if f:
                C[j][i:]=[a-f*b for a,b in zip(C[j][i:],C[i][i:])]
    if any(row[-1] for row in C[n:]):return None
    x=[mpq(0)]*n
    for i in reversed(range(n)):
        x[i]=C[i][-1]-sum((C[i][k]*x[k] for k in range(i+1,n) if C[i][k]),mpq(0))
    return x
def retry_solution(A,Y):
    """Presolve and use a different set of columns on difficult profiles.

    The floating solution is a proposal only. Try a nonconstant objective
    as well as feasibility, then recompute and check every entry over Q.
    """
    from scipy.optimize import linprog
    count=len(A[0])
    labels=np.arange(count)
    for method,objective in [('highs-ds',np.zeros(count)),
                             ('highs-ipm',np.zeros(count)),
                             ('highs-ds',np.mod(389*labels+101,997)/997.0),
                             ('highs-ds',np.sin(1.0+labels))]:
        ans=linprog(objective,A_eq=A,b_eq=np.array(Y,dtype=float),
                    method=method,options={'primal_feasibility_tolerance':1.e-10,
                                           'dual_feasibility_tolerance':1.e-10})
        if not ans.success:continue
        for tol in (0.,1.e-12,1.e-9):
            cols=np.flatnonzero(ans.x>tol).tolist()
            v=solve_rect([[row[j]for j in cols] for row in A],Y)
            if v is None or min(v,default=0)<0:continue
            den=math.lcm(*(int(z.denominator)for z in v))
            weights={int(j):int(z*den)for j,z in zip(cols,v)if z}
            if all(sum(row[i]*w for i,w in weights.items())==y*den
                   for row,y in zip(A,Y)):
                return den,weights
    return None

def solution(A,Y,return_sep=False):
    if not isinstance(A,tuple) or type(A[0][0]) is not int:
        A=tuple(tuple(int(x) for x in row) for row in A)
    H,F=model(A)
    y=np.array(Y,dtype=float)
    ix=np.arange(len(Y),dtype=np.int32)
    H.changeRowsBounds(len(ix),ix,y,y)
    for attempt in range(3):
        H.run()
        if H.getModelStatus()==hp.HighsModelStatus.kInfeasible:
            if return_sep:
                status,exists,d=H.getDualRay()
                return None,d
            return None
        if H.getModelStatus()!=hp.HighsModelStatus.kOptimal:
            H.setBasis()
            H.setOptionValue("simplex_strategy",4 if attempt==0 else 1)
            H.setOptionValue("primal_feasibility_tolerance",1.e-8 if attempt==0 else 1.e-10)
            H.setOptionValue("dual_feasibility_tolerance",1.e-8 if attempt==0 else 1.e-10)
            continue
        xv=np.array(H.getSolution().col_value)
        cols=np.flatnonzero(xv>2.e-10).tolist()
        v=solve_rect([[row[j] for j in cols] for row in A],Y)
        if v is not None and min(v,default=0)>=0:
            den=math.lcm(*(int(z.denominator) for z in v))
            weights={int(j):int(z*den) for j,z in zip(cols,v) if z}
            for row,y0 in zip(A,Y):
                if sum(row[i]*w for i,w in weights.items())!=y0*den:
                    raise ArithmeticError("exact check failed")
            return (den,weights)
        H.setBasis()
        H.setOptionValue("primal_feasibility_tolerance",1.e-10)
        H.setOptionValue("simplex_strategy",4 if attempt==0 else 1)
    # No floating solution is returned. A second search may recover an
    # alternative basis when the first support was numerically degenerate.
    return retry_solution(A,Y)
