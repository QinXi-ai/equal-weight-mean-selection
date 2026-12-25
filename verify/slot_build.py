"""Discovery for slots.py. Only positive, exactly reconstructed weights leave this module."""
from collections import Counter
from functools import lru_cache
from math import lcm
import numpy as np
import highspy as hp
from scipy.sparse import csc_matrix
from flint import fmpz_mat
from exact_laws import solve_rect
import high_slots as hs
from sparse_replay import fields
from universal import sums_exact
stats=Counter()


@lru_cache(2048)
def pool(H,R,l):
    ts=hs.templates(H,R,l)
    ids=tuple(tuple(x for z in t for x in (z.numerator,z.denominator))for t in ts)
    return ids,np.asarray(ts,dtype=float)


class Problem:
    def __init__(self,n,H,cap,l):
        self.H=H
        self.cap=cap
        self.l=l
        self.n=n
        self.groups=tuple(sums_exact(cap+(n,),n))
        pools=[pool(H,a[-1],l) for a in self.groups]
        reps=[len(p[0])for p in pools]
        self.starts=np.cumsum([0]+reps)
        r=np.repeat(np.asarray(self.groups,dtype='int32')[:,:-1],reps,axis=0).T
        a,C,Q=np.concatenate([p[1]for p in pools],axis=0).T
        rows=[np.ones(len(a)),*r]
        rows.extend(r[i]*(r[j]-(i==j))for i,j in fields(cap,())[0])
        rows.extend([a,*(a*r)])
        if H>=3:rows.append(C)
        rows.append(Q)
        self.m=m=len(rows)
        self.size=L=len(a)
        self.index=np.arange(m,dtype='int32')
        lp=self.lp=hp.Highs()
        lp.setOptionValue('output_flag',False)
        lp.setOptionValue('threads',1)
        lp.setOptionValue('presolve','off')
        lp.setOptionValue('solver','simplex')
        lp.setOptionValue('simplex_strategy',1)
        lp.setOptionValue('primal_feasibility_tolerance',1.e-9)
        lp.setOptionValue('dual_feasibility_tolerance',1.e-9)
        M=csc_matrix(np.asarray(rows,dtype=float))
        z=np.zeros(m)
        lp.addRows(m,z,z,0,[],[],[])
        c=np.zeros(L)
        lp.addCols(L,c,c,np.full(L,hp.kHighsInf),len(M.data),M.indptr,M.indices,M.data)

    def expand(self,idx):
        j=int(np.searchsorted(self.starts,idx,side='right'))-1
        full=self.groups[j]
        return full[:-1]+pool(self.H,full[-1],self.l)[0][idx-int(self.starts[j])]

    def recover(self,idx,y):
        if not idx:return None
        atoms=[self.expand(i)for i in idx]
        scale=lcm(*(u for item in atoms for u in item[-5::2]))
        cols=[]
        for a in atoms:
            r=a[:-6]
            tpl=tuple(p*(scale//q)for p,q in zip(a[-6::2],a[-5::2]))
            cols.append(hs.column(self.H,self.cap,r,tpl))
        first=1+len(self.cap)+len(fields(self.cap,())[0])
        den=lcm(*(u.denominator for u in y))
        rhs=[u.numerator*(den//u.denominator)*(1 if i<first else scale) for i,u in enumerate(y)]
        if len(idx)==self.m:
            try:
                z=fmpz_mat(cols).transpose().solve(fmpz_mat(self.m,1,rhs)).entries()
            except (ZeroDivisionError,ValueError):return None
            if min(z)<0:return None
            f=lcm(*(int(v.q) for v in z))
        else:
            z=solve_rect(list(zip(*cols)),rhs)
            if z is None or min(z)<0:return None
            f=lcm(*(int(v.denominator) for v in z))
        rec=[f*den]+[a+(int(v*f),)for a,v in zip(atoms,z)if v]
        assert sum(a[-1]for a in rec[1:])==rec[0]
        return rec

    def solve(self,y):
        lp=self.lp
        z=np.asarray(y,dtype=float)
        assert len(z)==self.m
        lp.changeRowsBounds(self.m,self.index,z,z)
        for i in range(2):
            lp.run()
            if lp.getModelStatus()==hp.HighsModelStatus.kInfeasible:return None
            if lp.getModelStatus()==hp.HighsModelStatus.kOptimal:
                status,idx=lp.getBasicVariables()
                if status==hp.HighsStatus.kOk:
                    sol=self.recover([int(j)for j in idx if j>=0],y)
                    if sol:return sol
                sol=self.recover(np.flatnonzero(np.asarray(lp.getSolution().col_value)>1.e-11).tolist(),y)
                if sol:return sol
            lp.setBasis()
            lp.setOptionValue('primal_feasibility_tolerance',1.e-10)
        return None


model=lru_cache(18)(Problem)


def solve(n,H,k,y):
    short=tuple(min(v,(2*v+4)//5+1)for v in k)
    for cap,l in dict.fromkeys([(short,2),(short,6),(k,6)]):
        p=model(n,H,cap,l)
        sol=p.solve(y)
        if sol:
            stats['short'+str(l) if cap==short else 'full']+=1
            return sol
    stats['fallback']+=1


def backup(key,codec,H,v):
    from compact_build import suggest
    from graded import problems
    import local_build as loc
    D0=suggest(codec,H,Counter(v))
    vertex=None
    for D in range(D0,2*codec.n+10):
        buf=[]
        for r,args in problems(codec,H,v,D):
            if len(r)==1:
                if vertex is None:vertex=loc.solve(codec,args)
                if not vertex:raise ArithmeticError((key,H,v,'vertex'))
                w=vertex
            else:w=loc.solve(codec,args)
            if not w:break
            buf.append(w)
        else:
            yield str(D)+'\n'
            yield from buf
            return
    raise ArithmeticError((key,H,v,D0,r))
