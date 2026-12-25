"""Simultaneous conditional regression on two exceptional counts."""
from fractions import Fraction as F
from itertools import product


def add(a,x,b,y):
    return tuple(a*r+b*s for r,s in zip(x,y))


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]


def regression(h,B,V,K):
    A,C,D=B
    a,b=K
    assert min(K)>0
    p,q=[dot(h,x) for x in V]
    U,W=[(A*x+C*y,C*x+D*y) for x,y in V]
    f=dot(V[0],U)
    g=dot(V[0],W)
    l=dot(V[1],W)
    X=a*(p*(1-p)-(a-1)*f)
    Y=-a*b*g
    Z=b*(q*(1-q)-(b-1)*l)
    determinant=X*Z-Y*Y
    assert 0<p<1 and 0<q<1 and X>0 and Z>0 and determinant>0
    P=add(Z*a/determinant,U,-Y*b/determinant,W)
    Q=add(-Y*a/determinant,U,X*b/determinant,W)
    B2=tuple(x+a*P[i]*U[j]+b*Q[i]*W[j] for x,(i,j) in zip(B,((0,0),(0,1),(1,1))))
    def shift(j,k):
        return add(1,h,1,add(a*p-j,P,b*q-k,Q))
    rhs=[1,a*p,b*q,a*b*(p*q-g)]
    if a>1:rhs.append(a*(a-1)*(p*p-f))
    if b>1:rhs.append(b*(b-1)*(q*q-l))
    def column(j,k):
        data=[1,j,k,j*k]
        if a>1:data.append(j*(j-1))
        if b>1:data.append(k*(k-1))
        return data
    return shift,B2,rhs,column


def inverse(cols):
    n=len(cols)
    assert n and all(len(x)==n for x in cols)
    mat=[[F(cols[j][i]) for j in range(n)]+[F(i==j) for j in range(n)] for i in range(n)]
    for k in range(n):
        pivot=next((j for j in range(k,n) if mat[j][k]),None)
        assert pivot is not None
        mat[k],mat[pivot]=mat[pivot],mat[k]
        mat[k]=[x/mat[k][k] for x in mat[k]]
        for j in range(n):
            if j!=k and mat[j][k]:
                mat[j]=[x-mat[j][k]*y for x,y in zip(mat[j],mat[k])]
    return [row[n:] for row in mat]


def search(h,B,profiles,K,V,T,n):
    import numpy as np
    import warnings
    from scipy.optimize import linprog,OptimizeWarning
    from finite_bridge_pair_scan import low
    try:shift,B2,rhs,column=regression(h,(B[0,0],B[0,1],B[1,1]),profiles,K)
    except AssertionError:return
    xx,xy,yy=B2
    mat=np.array([[xx,xy],[xy,yy]])
    a,b=K
    pts=sorted(product(range(a+1),range(b+1)),
               key=lambda jk:((jk[0]-rhs[1])**2+(jk[1]-rhs[2])**2,jk))
    valid=[]
    count=len(rhs)
    for j,k in pts:
        part=low(V,np.array(shift(j,k)),mat,T,min(T-1,n-j-k))
        if not part:continue
        valid.append((j,k,part))
        if len(valid)<count:continue
        M=np.array([column(a,b) for a,b,_ in valid]).T
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            fit=linprog(np.arange(len(valid),dtype=float)**2,A_eq=M,b_eq=rhs,
                        options={'threads':1},method='highs-ds')
        if not fit.success:continue
        active=np.flatnonzero(fit.x>1.e-8)
        if len(active)!=count:continue
        if abs(np.linalg.det(M[:,active]))<.1:continue
        return tuple(valid[j] for j in active)


def variable(h,B,profiles,K,V,T,n):
    """Propose a joint law with one extra constraint on covariance strength."""
    import numpy as np
    import warnings
    from scipy.optimize import linprog,OptimizeWarning
    from finite_bridge_pair_scan import low
    from finite_bridge_pair_precision import sweep
    try:shift,B2,rhs,column=regression(h,(B[0,0],B[0,1],B[1,1]),profiles,K)
    except AssertionError:return
    xx,xy,yy=B2
    mat=np.array([[xx,xy],[xy,yy]])
    a,b=K
    pts=sorted(product(range(a+1),range(b+1)),
               key=lambda jk:((jk[0]-rhs[1])**2+(jk[1]-rhs[2])**2,jk))
    valid=[]
    cols=[]
    rhs.append(1)
    count=len(rhs)
    slopes=np.array([.58,.72,.80,.865,.91,.94,.96,.975,.985,.995,1.,
                     1.005,1.015,1.025,1.04,1.06,1.09,1.14,1.2,1.3,1.5])
    grid=V[:,np.linspace(0,V.shape[1]-1,18).astype(int)]
    for j,k in pts:
        U=np.array(shift(j,k))
        L=min(T-1,n-j-k)
        if L<2:continue
        values=sweep(grid,U,mat,T,L,slopes)
        possible=np.flatnonzero(values<-.0001)
        if not len(possible):continue
        options=[]
        for order in (possible,possible[::-1]):
            for pos in order:
                beta=float(slopes[pos])
                if beta in options:break
                part=low(V,U,beta*mat,T,L)
                if not part:continue
                options.append(beta)
                valid.append((j,k,beta,part))
                cols.append([*column(j,k),beta])
                break
        if len(valid)<count:continue
        M=np.array(cols).T
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            fit=linprog(np.arange(len(valid),dtype=float)**2,A_eq=M,b_eq=rhs,
                        options={'threads':1},method='highs-ds')
        if not fit.success:continue
        active=np.flatnonzero(fit.x>1.e-8)
        if len(active)!=count:continue
        if abs(np.linalg.det(M[:,active]))<1.e-7:continue
        return tuple(valid[j] for j in active)
