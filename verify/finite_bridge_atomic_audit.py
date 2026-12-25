"""Independent evaluation of the count multipliers on every integer atom.

Reuses the input water and tail bounds, but avoids moving(), strict(),
atom(), moments() and the optimization package.  The normalized means
are varied at the corners of each rectangular coefficient range.
"""
from fractions import Fraction as F
from itertools import product
from math import lcm
from collections import Counter
import sys
from finite_bridge_atomic import Guard, TAUS
from finite_bridge_atomic_rows import restore, shapes, values
from universal_geom_guard import sqrt_up


def inspect(d,n,b,a,c,z,u,hi,V,Z,el,y):
    assert len(y)==12+len(TAUS) and max(y[5:])<=0
    qmin=max(F(1),4*a*z/(a+z))
    qmax=1/b
    if qmin>qmax:return 0
    r=2-F(1,n)
    rmin,rmax=r-qmax,r-qmin
    S=hi-z
    D=d-1
    U=Z-z*z/(1-2*z)
    eu=u*u/(1-2*u)
    L=min(u*S,hi*hi/d+V-z*z)
    if S>0:L=min(L,S*U/(S+2*U))
    upper=[]
    for tau in TAUS:
        if S*U==0:
            upper.append(F(0))
            continue
        v=U/(S+2*U)
        if tau<2*u:
            v=max(F(0),min(v,u-sqrt_up(u*u-u*tau/2)))
        assert tau*u>=4*v*u-2*v*v
        upper.append(min(D*tau**3/(27-27*tau)+(1-tau)*U,
                         U*(1-2*v)**2+S*2*v*v))
    assert min(U,S,L,el,eu)>=0
    K=(rmin*el-(qmax-1)*u,rmax*eu-(qmin-1)*z)
    J=((qmin-1)*(n-c)-rmax*Z,(qmax-1)*(n-a)-rmin*el)
    E=(0,rmax*min(U,Z-el))
    dx=u-z
    da=c-a
    cut_x=cut_a=F(0)
    assert K[0]<=K[1] and J[0]<=J[1] and E[0]<=E[1]
    # Each expression is separately affine in the six arguments below.
    s1=sum(t*j for t,j in zip(TAUS,y[12:]))
    s0=sum(y[12:])
    for X,A,g,h,m,q in product((z,u),(a,c),K,J,E,(qmin,qmax)):
        lx=(y[0]*(1-(X+z)/n+2*g+q*(X-z))+y[2]*(h-A/n)-y[3]+
            y[5]*(2*m+2*z-D)-y[7]+y[8]+y[9]+y[10]*(2*m+2*z-1)-y[11]+s1-D*s0)
        la=(y[1]*(1-(A+a)/n+2*h+q*(A-a))+y[2]*(g-z/n+q*(X-z))+y[4]+
            y[5]*2*z-y[6]+y[8]+y[10]*(2*z-1)-y[11]+s1)
        cut_x=min(cut_x,lx)
        cut_a=min(cut_a,la)
    # Reconstruct the unexpanded table at the lower corner.
    def mul(X):
        assert len(X)==len(y)
        return sum(z1*z2 for z1,z2 in zip(y,X) if z1)
    T=n-a
    s=T-z
    rhs=mul([z-z*z/n,a-a*a/n,-a*z/n,-z,a,
             r*L-D*z-2*z*s,T+r*Z,-z-r*el,-s,z+r*eu,
             r*L+(1-2*z)*s,s+r*upper[0]]+
            [r*v-D*z-t*s for t,v in zip(TAUS,upper)])
    rhs+=dx*cut_x+da*cut_a
    assert rhs>0
    def val(k,l,t,occupied):
        m=n-k-l
        return b*rhs-mul([(k-z)**2,(l-a)**2,(k-z)*(l-a),t*k,t*l,
                          2*(occupied-z)*m-D*k+L,n-l+Z,-k-el,-m,k+eu,
                          (1-2*z)*m+L,m+upper[0]]+
                         [(2*occupied-v)*m-D*k+p for v,p in zip(TAUS,upper)])
    count=0
    for t,occupied in product((-1,1),(0,1)):
        # Interpolate the atom polynomial from six independent evaluations.
        c0=val(0,0,t,occupied)
        u1=val(1,0,t,occupied)-c0
        v1=val(0,1,t,occupied)-c0
        k2=(val(2,0,t,occupied)-c0-2*u1)/2
        l2=(val(0,2,t,occupied)-c0-2*v1)/2
        kl=val(1,1,t,occupied)-c0-u1-v1
        coef=(c0,u1-k2,v1-l2,k2,l2,kl)
        scale=lcm(*(v.denominator for v in coef))
        C,K1,L1,K2,L2,KL=[int(v*scale) for v in coef]
        for k in (range(1,n+1) if occupied else (0,)):
            for l in range(n-k+1):
                assert C+k*(K1+K2*k+KL*l)+l*(L1+L2*l)>0,(d,n,k,l,t)
                count+=1
    assert count==(n+1)*(n+2)
    return count


def run(dual,shape_path):
    table={rec[:2]:rec[2] for rec in shapes(shape_path)}
    stats=Counter()
    for (d,n),(tool,boxes) in restore(dual).items():
        guard=Guard(d,n,values(d,n,n,table[d,n])[0])
        def additional(a,c,z,u,rhs,den):
            lo,hi,var,Z=guard.dispersion_info(a,c,z,u)
            stats['atoms']+=inspect(d,n,guard.lam,a,c,z,u,hi,var,Z,
                                    max(F(0),rhs/den),boxes[a,c,z,u])
            stats['rectangles']+=1
            return 'inspected'
        guard.additional=additional
        for key in boxes:assert guard.spread(*key)=='inspected'
        stats['cells']+=1
    print('PASS complete integer enumeration',dual,dict(stats),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    if '--joint' in sys.argv:
        from finite_bridge_joint import Guard
        sys.argv.remove('--joint')
    for path in sys.argv[2:]:run(path,sys.argv[1])
