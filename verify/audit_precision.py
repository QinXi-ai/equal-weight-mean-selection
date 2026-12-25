"""Fractional checks of the inverse-covariance criterion and its low block."""
from fractions import Fraction as F
from itertools import combinations
from random import Random


def eye(m):
    return [[F(i==j)for j in range(m)]for i in range(m)]


def diag(d):
    return [[F(i==j)*v for j in range(len(d))]for i,v in enumerate(d)]


def main_diag(A):return [row[i]for i,row in enumerate(A)]


def tr(A):return [list(v)for v in zip(*A)]


def mul(*args):
    A=args[0]
    for b in args[1:]:
        B=tr(b)
        assert len(A[0])==len(B[0])
        A=[[sum(x*y for x,y in zip(row,col))for col in B]for row in A]
    return A


def bil(A,x):return mul([x],A,tr([x]))[0][0]


def vec(A,x):return mul([x],tr(A))[0]


def plus(A,B,k=1):
    return [[x+k*y for x,y in zip(a,b)]for a,b in zip(A,B)]


def scale(A,k):return [[x*k for x in a]for a in A]


def had(A,B):return [[x*y for x,y in zip(a,b)]for a,b in zip(A,B)]


def inverse(A):
    n=len(A)
    U=[a+b for a,b in zip(A,eye(n))]
    for i in range(n):
        v=U[i][i]
        assert v!=0
        U[i]=[x/v for x in U[i]]
        for j in range(n):
            if j==i:continue
            w=U[j][i]
            U[j]=[x-w*y for x,y in zip(U[j],U[i])]
    return [a[n:]for a in U]


def positive(A):
    assert A==tr(A)
    while A:
        t=A[0][0]
        assert t>0
        A=[[v-x*y/t for v,y in zip(row[1:],A[0][1:])]for row,x in zip(A[1:],A[0][1:])]


def algebra():
    rng=Random(456)
    cnt=0
    for i in range(1,101):
        r=F(i,400)
        u=r/((1-2*r)*(1-3*r))
        assert (1-2*r)**2*u*(1-r*u)-r==r*r*(1-4*r)/(1-3*r)**2
        assert u*(1-4*r)<r/(1-r)
    for m in range(2,8):
        for rank in range(1,5):
            # Construct the precision first. The p_i themselves may be
            # irrational. L_i=1-2p_i can be replaced by a rational value
            # with L_i^2<=1-4s_i when testing the matrix bound.
            R=[[F(rng.randint(-4,4),8)for i in range(rank)]for j in range(m)]
            J=mul(R,tr(R))
            assert max(main_diag(J))<=1
            Z=diag([F(rng.randint(4,17))for i in range(m)])
            D=inverse(Z)
            V=inverse(plus(Z,J))
            M=had(V,V)
            H=plus(D,V,-1)
            r=[1-s/d for s,d in zip(main_diag(V),main_diag(D))]
            for b,s,c in zip(r,main_diag(V),main_diag(J)):assert 0<=b<=s*c<=s<=F(1,4)
            L=diag([rng.choice([-1,1])*(1-4*x)for x in main_diag(V)])
            U=diag([q/((1-2*q)*(1-3*q))if q else v/2 for q,v in zip(r,main_diag(D))])
            positive(plus(D,mul(U,L,L),-1))
            H0=mul(M,Z,U,Z,M)
            positive(plus(H0,had(H,V),-1))
            B=mul(inverse(M),L)
            A=mul(tr(B),had(H,mul(V,Z,V)),B)
            positive(plus(Z,A,-1))
            Q=[[F(0)]*m for _ in range(m)]
            for j,k in combinations(range(m),2):Q[j][k]=Q[k][j]=F(rng.randint(-3,4),5)
            W=plus(Q,diag(vec(inverse(M),main_diag(mul(V,Q,V)))),-1)
            assert not any(main_diag(mul(V,W,V)))
            v=[F(rng.randint(-3,3),9)for j in range(m)]
            x=vec(B,v)
            X=diag(x)
            # V' = V X V, diag(V'') = -2 v^2.
            assert main_diag(mul(V,X,V))==vec(L,v)
            A0=mul(V,X,V,X,V)
            xx=vec(inverse(M),[2*(y+z*z)for y,z in zip(main_diag(A0),v)])
            ddy=plus(scale(A0,2),mul(V,diag(xx),V),-1)
            assert main_diag(ddy)==[-2*z*z for z in v]
            hess=bil(Q,v)+sum(main_diag(mul(Q,ddy)))/2
            assert hess==bil(W,v)-bil(had(H,mul(V,W,V)),x)
            cnt+=1
    print('PASS precision gauge, derivative, contraction and scalar bounds',cnt,100,flush=True)


def low():
    from audit_projections import beta_upper
    rng=Random(92)
    good=cnt=0
    for d in (8,16,32,72,190):
        for n in (7,11,18,130,210):
            b=beta_upper(d,n)
            theta=(1-b)/(1-b/n)
            for k in (2,3,5,8):
                t=[theta*F(rng.randint(1,50),50)for _ in range(k)]
                g=[(1-b-(1-b/n)*x)/(1-2*x)for x in t]
                h=[x*y for x,y in zip(t,g)]
                p=[x-y for x,y in zip(t,h)]
                A=n-sum(t)
                sig=sum(h)/A
                score=(sum(x*y*y for x,y in zip(t,g))+sum(h)**2/A)/b
                assert 0<=score<1
                V=plus(plus(diag([b*x for x in t]),mul(tr([t]),[t]),-b/n),mul(tr([h]),[h]),-1)
                assert main_diag(V)==[x*(1-x)for x in p]
                J=[[1/(b*A)+(x+sig)*(y+sig)/(b*b*(1-score))for y in g]for x in g]
                assert inverse(V)==plus(diag([1/(b*x)for x in t]),J)
                good+=max(main_diag(J))<=1
                cnt+=1
    print('PASS Woodbury low block identity',cnt,'with sufficient criterion',good,flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    algebra()
    low()


if __name__=='__main__':tests()
