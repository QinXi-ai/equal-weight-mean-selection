"""Conditional high-tag moment templates, with a rational discovery and replay core."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement as multisets
from math import lcm
from universal import sums_exact
from verify_tail94 import hull
from sparse_replay import fields


def valid_fraction(a,l,H):
    if l==1:return True
    return F(1,H)<=a<=1-F(1,H) and abs(1-2*a)*l<=1


@lru_cache(999)
def templates(H,R,lmax=6):
    """All triples (baseline, edge between two baseline labels, quadratic term)."""
    assert H>=2 and R>=0
    out=set()
    for j in range(min(H-1,R)+1):
        # Put R-j copies on a tag chosen with weights w. The others form a
        # uniform j-subset among the remaining H-1 tags.
        a=F(j,H-1)
        C=a*F(j-1,H-2) if H>2 else F(0)
        out.add((a,C,F(0)))
    if R<2:return tuple(sorted(out))
    if H==2:
        for a in (F(0),F(1,2)):
            out.add((a,F(0),(R-1)*(R-2*a)))
    for l in range(1,lmax+1):
        for D in range(max(0,l*(R-H)),l*R+1):
            E=F(D,l)
            a=(R-E)/H
            # l=1 is independent uniforms and multinomial extras.
            if not valid_fraction(a,l,H):continue
            C=a*(H*a-1)/(H-1) if H>2 else F(0)
            out.add((a,C,F(D*(D-1),l*l)))
    return tuple(sorted(out))


def target(n,b,H,points,k):
    """The true low-group polynomial and the constant, linear and quadratic data."""
    alpha=1+b/n
    theta=(1-b)/(1-b/n)
    eta=1-b
    K=2*b-alpha
    a=[(x,z*K) for x,z in points]
    X=n-H*theta-sum(v[0]*w for v,w in zip(a,k))
    Y=n-b-H*eta-sum(v[1]*w for v,w in zip(a,k))
    q=X*Y-sum((x*z+(K*x-z)/2)*w for (x,z),w in zip(a,k))
    y=[F(1)]
    y.extend(w*(alpha*x+z)/2 for (x,z),w in zip(a,k))
    y.extend(k[i]*(k[j]-(i==j))*(a[i][0]*a[j][1]+a[i][1]*a[j][0])/2
             for i,j in fields(k,())[0])
    y.append(theta)
    y.extend(w*(eta*x+theta*z)/2 for (x,z),w in zip(a,k))
    if H>=3:y.append(theta*eta)
    y.append(q)
    return y


def column(H,k,r,template):
    a,C,Q=template
    y=[1,*r]
    y.extend(r[i]*(r[j]-(i==j))for i,j in fields(k,())[0])
    y.append(a)
    y.extend(u*a for u in r)
    if H>=3:y.append(C)
    y.append(Q)
    return y


def atoms(n,H,k,short,lmax=6):
    for c in sums_exact(short+(n,),n):
        for t in templates(H,c[-1],lmax):
            yield c[:-1],t


def ask(n,H,k,y,lmax=6):
    """Floating point discovery only."""
    import numpy as np
    import highspy as hp
    from scipy.sparse import csc_matrix
    short=tuple(min(v,(v+1)//2+2) for v in k)
    for caps in dict.fromkeys([short,k]):
        cols=[column(H,k,r,t) for r,t in atoms(n,H,k,caps,lmax)]
        M=np.asarray(cols,dtype=float).T
        A=csc_matrix(M)
        m,L=M.shape
        z=np.array(y,dtype=float)
        lp=hp.Highs()
        lp.setOptionValue('output_flag',False)
        lp.setOptionValue('threads',1)
        lp.setOptionValue('presolve','off')
        lp.setOptionValue('solver','simplex')
        lp.addRows(m,z,z,0,[],[],[])
        c=np.zeros(L)
        lp.addCols(L,c,c,np.full(L,hp.kHighsInf),len(A.data),A.indptr,A.indices,A.data)
        lp.run()
        if lp.getModelStatus()==hp.HighsModelStatus.kOptimal:return True
    return False


def sample(n,d,Hs=None,g=None,b=None):
    if g is None:
        import nested
        key,b,g,boxes=nested.specs(n,d)
    knots=hull(g)[1:-1]
    for H in Hs or range(d+1,1,-1):
        m=d+1-H
        tests=[(v,)*m for v in knots]
        if m>=2:tests+=[(a,)*(m//2)+(c,)*(m-m//2) for a,c in multisets(knots,2) if a!=c]
        out=[]
        for prof in dict.fromkeys(tests):
            data=Counter(prof)
            k=tuple(data.values())
            y=target(n,b,H,tuple(data),k)
            out.append(int(ask(n,H,k,y)))
        print('sample',n,d,H,''.join(map(str,out)),flush=True)
