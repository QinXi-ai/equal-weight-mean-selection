"""Exact coefficient audit over the quadratic field of each branch.

The interval guards certify all shape inequalities independently. Here we
rebuild the exceptional-count laws and eliminate the square roots at each leaf
by their exact Gram matrices before summing the mixed moments.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt,ceil
import sys
try:
    from gmpy2 import mpq as F
except ImportError:
    F=Fraction
from finite_bridge_freeze import contents
from finite_bridge_regression_rows import read


def scalar(x):
    return F(x.numerator,x.denominator) if isinstance(x,Fraction) else F(x)


class Q:
    """An element a+b sqrt(D) with the positive real embedding."""
    __slots__=('a','b')
    D=0

    def __init__(self,a,b=0):
        self.a=scalar(a)
        self.b=scalar(b)

    def __neg__(self):return Q(-self.a,-self.b)

    def __add__(self,x):
        if isinstance(x,Q):return Q(self.a+x.a,self.b+x.b)
        return Q(self.a+scalar(x),self.b)

    __radd__=__add__

    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x

    def __mul__(self,x):
        if isinstance(x,Q):
            return Q(self.a*x.a+self.b*x.b*self.D,self.a*x.b+self.b*x.a)
        return Q(self.a*scalar(x),self.b*scalar(x))

    __rmul__=__mul__

    def reciprocal(self):
        norm=self.a*self.a-self.b*self.b*self.D
        assert norm
        return Q(self.a/norm,-self.b/norm)

    def __truediv__(self,x):
        if isinstance(x,Q):return self*x.reciprocal()
        return self*(F(1)/scalar(x))

    def __rtruediv__(self,x):return self.reciprocal()*x

    def __eq__(self,x):
        if isinstance(x,Q):return self.a==x.a and self.b==x.b
        return not self.b and self.a==x

    def positive(self):
        if not self.b:return self.a>0
        if self.b<0:return self.a>0 and self.a*self.a>self.b*self.b*self.D
        return self.a>=0 or self.a*self.a<self.b*self.b*self.D

    def __lt__(self,x):return (x-self).positive()
    def __gt__(self,x):return (self-x).positive()


def root(d,n,h):
    D=d-2*h+1
    disc=h*D*(4*n*(d-h)*(n-h)+h*D)
    s=isqrt(disc)
    Q.D=disc
    r=Q(s) if s*s==disc else Q(0,1)
    a=h*(2*n*(d-h)-D)
    x=(a-r)/(2*n*(h-1))
    assert x>h and x<d and 2*n*(h-1)*x<a
    assert n*(h-1)*x*x-a*x+n*h*(d-h)*(d-h+1)==0
    return x


def natural(x):
    assert x.denominator==1 and x>=0
    return int(x)


def weights(cols,target):
    """Solve the ordinary rather than factorial count moment system."""
    size=len(cols)
    assert len(target)==size
    mat=[[scalar(col[i]) for col in cols] for i in range(size)]
    rhs=[x if isinstance(x,Q) else Q(x) for x in target]
    for i in range(size):
        index=next(j for j in range(i,size) if mat[j][i])
        mat[index],mat[i]=mat[i],mat[index]
        rhs[index],rhs[i]=rhs[i],rhs[index]
        p=mat[i][i]
        rhs[i]=rhs[i]/p
        mat[i]=[x/p for x in mat[i]]
        for j in range(size):
            if i==j or not mat[j][i]:continue
            q=mat[j][i]
            mat[j]=[x-q*y for x,y in zip(mat[j],mat[i])]
            rhs[j]=rhs[j]-q*rhs[i]
    assert all(p>0 for p in rhs) and sum(rhs)==1
    for i,y in enumerate(target):
        assert sum(w*c[i] for c,w in zip(cols,rhs))==y
    return rhs


def times(A,v):
    return (A[0]*v[0]+A[1]*v[1], A[1]*v[0]+A[2]*v[1])


def dot(v,w):return v[0]*w[0]+v[1]*w[1]


def sym(v):return v[0]*v[0],v[0]*v[1],v[1]*v[1]


def comp(a,v,b,w):return tuple(a*x+b*y for x,y in zip(v,w,strict=True))


def point(t,y):
    return 1/(1-(y-t)**2/(t*t*(1-2*y)))


def initial(rec,M,high):
    d,n,h=rec[:3]
    x=root(d,n,h)
    b=x/d
    alpha=1+b/n
    ell=alpha*F(d*(M-1),M*(d-1))
    assert ell>1
    A=1-1/ell,Q(0),1/ell
    profiles=[]
    for y,r in high:
        a=r*y*F(d,M)
        p=a*(b-alpha*y)/(1-2*y)
        assert 0<p<1
        profiles.append((p,a*alpha-p))
    return (Q(1),Q(0)),A,profiles


def leaf(T,n,j,h,A,form,stats):
    L,theta,R,S,*extra=form
    L=natural(L)
    assert 2<=L<T and L+sum(j)<=n and -1<theta<1
    assert 0<R<1/F(L) and 0<S<1/F(L)
    rho,f,w=map(scalar,extra or (0,1,0))
    assert -1<rho<1 and f>0
    co,si=(1-w*w)/(1+w*w),2*w/(1+w*w)
    # (xi, c+xi*s, rho*(xi*c-s)) are the coefficients multiplying
    # the mean perturbation and the two negative-covariance directions.
    xi=(f,-1/f)
    ps=1/(1+f*f),f*f/(1+f*f)
    assert sum(p*x for x,p in zip(xi,ps))==0
    assert sum(p*(co+x*si)**2 for x,p in zip(xi,ps))==1
    assert sum(p*(co+x*si)*rho*(x*co-si) for x,p in zip(xi,ps))==0
    assert sum(p*(x*x-rho*rho*(x*co-si)**2) for x,p in zip(xi,ps))==1-rho*rho
    # The remaining boost sends (W,Z) to (W-theta Z,Z-theta W)
    # divided by sqrt(1-theta^2). Compare its signed Gram entries.
    assert (1-theta*theta)>0 and co*co+si*si==1
    delta=F(T*(L-1),L*(T-1))
    H=sym(h)
    B=comp(1/delta,A,1-1/delta,H)
    a,s,b=B
    assert b>0 and s*s/b-a>0
    # W=(s/sqrt(b),sqrt(b)), Z=(sqrt(s^2/b-a),0) in the two bases.
    gram=s*s/b-(s*s/b-a),s,b
    inc=F(L*(L-1),T*(T-1))*F(T*T,L*L)
    low=comp(inc,H,-inc,gram)
    assert low==comp(1,H,-1,A)
    stats['leaves']+=1
    if extra:stats['rotated leaves']+=1
    return low


def sequential(h,A,V,K,order,tree,stats,prior=(0,0)):
    i,*after=order
    k,v=K[i],V[i]
    p=dot(h,v)
    m=k*p
    G=times(A,v)
    variance=k*(p*(1-p)-(k-1)*dot(v,G))
    assert 0<p<1 and variance>0
    values=[natural(row[0]) for row in tree]
    assert values==sorted(set(values)) and max(values)<=k
    probs=weights([(1,j) if k==1 else (1,j,j*j) for j in values],
                  [1,m] if k==1 else [1,m,m*m+variance])
    base=comp(1,A,k*k/variance,sym(G))
    shift=tuple(map(scalar,tree[0][2:]))
    if shift:assert not after and len(shift) in (1,3)
    gamma,x,z=(shift+(0,0,0))[:3]
    if len(shift)==3:stats['matrix adjustments']+=1
    for j,w,row in zip(values,probs,tree,strict=True):
        assert tuple(map(scalar,row[2:]))==shift
        u=comp(1,h,k*(m-j)/variance,G)
        beta=1+gamma*(j-m)
        assert beta>0
        B=comp(beta,base,j-m,(0,x,z))
        js=(j,prior[1]) if i==0 else (prior[0],j)
        if after:
            for weight,s,*other in sequential(u,B,V,K,after,row[1],stats,js):
                yield w*weight,s,*other
        else:yield w,js,u,B,row[1]


def simultaneous(h,A,V,K,version,tree,stats):
    a,b=K
    assert min(K)>0
    p,q=(dot(v,h) for v in V)
    m,n=a*p,b*q
    U,W=(times(A,v) for v in V)
    x=a*(p*(1-p)-(a-1)*dot(U,V[0]))
    y=-a*b*dot(U,V[1])
    z=b*(q*(1-q)-(b-1)*dot(W,V[1]))
    D=x*z-y*y
    assert x>0 and z>0 and D>0
    # Orthogonalize the two count columns before solving the regression.
    U=tuple(a*r for r in U)
    Z=comp(b,W,-y/x,U)
    B=comp(1,A,1/x,sym(U))
    B=comp(1,B,x/D,sym(Z))
    def cols(i,j,cross,sq1,sq2,beta):
        v=[1,i,j,cross]
        if a>1:v.append(sq1)
        if b>1:v.append(sq2)
        if version==3:v.append(beta)
        return v
    pts=[]
    for row in tree:
        assert len(row)==(3 if version==2 else 4)
        i,j=map(natural,row[:2])
        r=scalar(row[2]) if version==3 else F(1)
        assert i<=a and j<=b and r>0
        pts.append((i,j,r))
    target=cols(m,n,m*n+y,m*m+x,n*n+z,1)
    probs=weights([cols(i,j,i*j,i*i,j*j,r) for i,j,r in pts],target)
    assert sum(p*r for p,(_,_,r) in zip(probs,pts))==1
    stats['joint laws']+=1
    if version==3:stats['variable joint laws']+=1
    for (i,j,r),w,row in zip(pts,probs,tree,strict=True):
        u=comp(1,h,(m-i)/x,U)
        u=comp(1,u,((n-j)*x-(m-i)*y)/D,Z)
        yield w,(i,j),u,tuple(r*v for v in B),row[-1]


def block(state,M,n,K,version,tree,stats):
    h,A,V=state
    order=[i for i,k in enumerate(K) if k]
    if version==1:order.reverse()
    assert version in (0,1,2,3)
    source=(sequential(h,A,V,K,order,tree,stats) if version<2 else
            simultaneous(h,A,V,K,version,tree,stats))
    terms=[(w,js,u,leaf(M-sum(K),n,js,u,B,form,stats)) for w,js,u,B,form in source]
    assert sum(w for w,j,u,L in terms)==1
    for i in range(2):
        assert sum(w*u[i] for w,j,u,L in terms)==h[i]
    target=comp(1,sym(h),-1,A)
    for r in range(3):assert sum(w*L[r] for w,j,u,L in terms)==target[r]
    for i in order:
        p=dot(h,V[i])
        assert sum(w*j[i] for w,j,u,L in terms)==K[i]*p
        g=times(A,V[i])
        for r in range(2):
            assert sum(w*j[i]*u[r] for w,j,u,L in terms)==K[i]*(p*h[r]-g[r])
        for r in order:
            z=sum(w*j[i]*(j[r]-(i==r)) for w,j,u,L in terms)
            assert z==K[i]*(K[r]-(i==r))*(p*dot(h,V[r])-dot(g,V[r]))
    stats['count configurations']+=1


def single(rec,t,cert,stats):
    z,M,rows=cert
    M=natural(M)
    u=point(t,z)
    state=initial(rec,M,[(z,u)])
    for k,row in enumerate(rows,1):
        tree=[]
        for p in row:
            assert len(p) in (5,6,8,11)
            tree.append((p[0],(*p[1:5],*p[8:]),*p[5:8]))
        block(state,M,rec[1],(k,0),0,tree,stats)
    stats['single laws']+=1


def nested(rec,t,M,ext,stats):
    if not ext:
        assert t<=rec[5]
        return
    if len(ext)!=3:
        assert rec[5]<t<=ext[0]
        stats['external regression extensions']+=1
        return
    z,r,rows=ext
    y=rec[5]
    assert y<t<=z and rec[1]<r<=M
    p=t*(t-y)*(1-2*z)/(z*(z-y)*(1-2*t)*point(y,z))
    assert 0<p<=1 and len(rows)>=ceil(1+(r-1)*p)
    single(rec,y,ext,stats)
    stats['nested laws']+=1


def pair(rec,proof,stats):
    t,u,z,M,ext,blocks=proof
    nested(rec,t,M,ext,stats)
    M=natural(M)
    s=min(z,t*u/(2*t-u)) if u<2*t else z
    state=initial(rec,M,[(u,point(t,u)),(z,point(s,z))])
    cap=max(k-j for k,row in enumerate(blocks,1) for j,item in enumerate(row) if item)
    for k,row in enumerate(blocks,1):
        assert len(row)==k+1
        for j,item in enumerate(row):
            assert bool(item)==(k-j<=cap)
            if not item:
                stats['excluded by type']+=1
                continue
            version,tree=item
            block(state,M,rec[1],(j,k-j),natural(version),tree,stats)
    stats['pair laws']+=1


def main(args):
    if not __debug__:raise RuntimeError('Use assertions')
    scripts=('finite_bridge_pair_rows.py','finite_bridge_single_rows.py','finite_bridge_slide.py')
    labels=args or [r[-1] for r in contents(48)[1] if r[0] in scripts and r[1]=='check']
    total=Counter()
    for idx in labels:
        stats=Counter()
        for rec,joint,cert,boxes in read(idx):
            if idx.startswith('pair'):pair(rec,cert,stats)
            elif idx.startswith('single'):single(rec,rec[5],cert,stats)
            else:
                assert idx.startswith('slide')
                t,ext,outer=cert
                nested(rec,t,outer[1],ext,stats)
                single(rec,t,outer,stats)
            stats['records']+=1
        assert stats['records']>0
        print('PASS quadratic field',idx,dict(stats),flush=True)
        total.update(stats)
    print('PASS all exact identities',len(labels),'batches',dict(total),flush=True)


if __name__=='__main__':main(sys.argv[1:])
