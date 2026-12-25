"""Dual separation in the two largest counts, with an exact integer check.

Floating LP solutions only supply multipliers. See FINITE_BRIDGE_ZH.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm
import sys
import warnings
from universal_geom_min_guard import Guard as Minimum, choose, X_interval, I
from universal_geom_guard import sqrt_up


TAUS=tuple(F(t,20) for t in range(15))


def water_coefficients(d,S,U,u):
    """Bound E + R by tau E + r L_tau using the remaining water moment."""
    assert U>=0 and S>=0 and 0<u<F(1,2)
    if S==0 or U==0:return tuple(F(0) for _ in TAUS)
    out=[]
    for tau in TAUS:
        v=U/(S+2*U)
        if tau<2*u:
            v=min(v,max(F(0),u-sqrt_up(u*(u-tau/2))))
        assert 4*v-2*v*v/u<=tau
        out.append(min((1-tau)*U+(d-1)*tau**3/(27*(1-tau)),
                       (1-2*v)**2*U+2*v*v*S))
    return tuple(out)


def extra(d,n,A,x,U,r):
    S=n-A-x
    return (S+r*U[0],)+tuple(-(d-1)*x-t*S+r*L for t,L in zip(TAUS,U))


def moments(d,n,A,x,L,Z,el,eu,U,r):
    T=n-A
    S=T-x
    return (x*(1-x/n),A*(1-A/n),-A*x/n,-x,A,
            -(d-1)*x-2*x*S+r*L,T+r*Z,-x-r*el,-S,x+r*eu,(1-2*x)*S+r*L)+extra(d,n,A,x,U,r)


def atom(d,n,A,x,L,Z,el,eu,U,k,j,t,indicator):
    m=n-k-j
    ts=tuple(map(float,TAUS)) if isinstance(x,float) else TAUS
    return ((k-x)**2,(j-A)**2,(k-x)*(j-A),t*k,t*j,
            (2*indicator-2*x)*m-(d-1)*k+L,n-j+Z,-k-el,-m,k+eu,(1-2*x)*m+L,
            m+U[0])+tuple((2*indicator-tau)*m-(d-1)*k+ll for tau,ll in zip(ts,U))


def dot(y,x):
    return sum(t*v for t,v in zip(y,x) if t)


def strict(d,n,b,a,c,z,u,info,y,adjust=0):
    """Check positivity of the mass coefficient and all triangular atoms."""
    assert len(y)==12+len(TAUS) and all(v<=0 for v in y[5:]) and all(type(v) is int for v in y)
    assert 0<z<=u<F(1,2) and a<=c and b>0
    v,w,h,i,j,r,s,t,g,p,f,e,*weights=y
    sw=sum(weights)
    st=dot(weights,TAUS)
    dx=(u-z)**2/4
    dA=(c-a)**2/4
    loss=max(0,-v*(1+b/n)+2*b*(r+f))*dx+max(0,-w*(1+b/n))*dA
    loss_R=max(0,-F(v,n)+2*(r+f))*dx+max(0,-F(w,n))*dA
    for A in dict.fromkeys((a,c)):
        for x in dict.fromkeys((z,u)):
            R=dot(y,moments(d,n,A,x,*info,2-F(1,n)))+adjust
            if R<=loss_R:return False
            zero=b*R-dot(y,atom(d,n,A,x,*info,0,0,0,0))-loss
            a0=2*v*x+h*A+r*(d-1-2*x)+t-g-p+f*(1-2*x)+e+(d-1)*sw-st
            b0=2*w*A+h*x-2*r*x+s-g+f*(1-2*x)+e-st
            D=lcm(zero.denominator,a0.denominator,b0.denominator)
            C=int(zero*D)
            U=int(a0*D)
            V=int(b0*D)
            for sign in (-1,1):
                for k in range(n+1):
                    step=2*(r+sw) if k else 0
                    M=n-k
                    cn=C+U*k-D*((v*k+i*sign)*k+step*M)
                    ln=V+D*(step-j*sign-h*k)
                    if min(cn,cn+M*(ln-D*w*M))<=0:return False
                    if w<0 and 2*D*w*M<ln<0:
                        l=ln//(2*D*w)
                        if min(cn+l*(ln-D*w*l),cn+(l+1)*(ln-D*w*(l+1)))<=0:return False
    return True


def moving(d,n,b,a,c,z,u,info,y):
    """Compare the same normalized law at its true parameters and the lower corner."""
    v,w,h,i,j,r,s,t,g,p,f,e,*weights=y
    L,Z,el,eu,U=info
    st=dot(weights,TAUS)
    qm=max(F(1),4*a*z/(a+z))
    qp=1/b
    if qm>qp:return True
    rp=2-F(1,n)-qm
    rm=2-F(1,n)-qp
    dx,da=u-z,c-a
    kmin=-(qp-1)*u+rm*el
    kmax=-(qm-1)*z+rp*eu
    lmin=(qm-1)*(n-c)-rp*Z
    lmax=(qp-1)*(n-a)-rm*el
    Emax=rp*min(Z-el,U[0])
    if Emax<0:return True
    def term(t,left,right):
        assert left<=right
        return t*(left if t>=0 else right)
    xloss=term(v,1-(u+z)/n+2*kmin,1-2*z/n+2*kmax+qp*dx)+term(h,lmin-c/n,lmax-a/n)-i
    xloss+=r*(-(d-1)+2*z+2*Emax)-t+g+p+f*(2*z-1+2*Emax)-e-(d-1)*sum(weights)+st
    aloss=term(w,1-(a+c)/n+2*lmin,1-2*a/n+2*lmax+qp*da)
    aloss+=term(h,kmin-z/n,kmax+qp*dx-z/n)+j+2*r*z-s+g-f*(1-2*z)-e+st
    adjust=min(0,xloss)*dx+min(0,aloss)*da
    return strict(d,n,b,a,a,z,z,info,y,adjust)


@lru_cache(maxsize=48)
def samples(n,full):
    import numpy as np
    keys=range(n+1) if full else sorted(set([0,1,2,3,n-1,n]))
    return np.array([(k,j,t) for k in keys for j in range(n-k+1) for t in (-1,1)],dtype=float).T


def suggest(d,n,b,a,c,z,u,info,full=False):
    import numpy as np
    from scipy.optimize import linprog, OptimizeWarning
    k,j,t=samples(n,full)
    info=tuple(map(float,info[:4]))+(tuple(map(float,info[4])),)
    A,x=float((a+c)/2),float((z+u)/2)
    R=np.array(moments(d,n,A,x,*info,2-1/n),dtype=float)
    mat=np.column_stack(atom(d,n,A,x,*info,k,j,t,k>0))
    mat=np.vstack((mat-float(b)*R,-R))
    mat=np.column_stack((mat,np.ones(len(mat))))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",category=OptimizeWarning)
        sol=linprog([0.]*len(R)+[-1.],A_ub=mat,b_ub=np.zeros(len(mat)),
                    bounds=[(-1.,1.)]*5+[(-1.,0.)]*(len(R)-5)+[(0.,None)],
                    method='highs-ds',options={'threads':1})
    if not sol.success or sol.fun>=-1e-9:return None
    return tuple(int(round(v*10**10)) for v in sol.x[:-1])


class Guard(Minimum):
    def __init__(self,*args,replay=None):
        super().__init__(*args)
        self.candidates=[]
        self.atoms=[]
        self.replay=replay

    def additional(self,a,c,z,u,rhs,den):
        old=super().additional(a,c,z,u,rhs,den)
        if old or (c-a)*16>self.n:return old
        d,n,b=self.d,self.n,self.lam
        info=self.dispersion_info(a,c,z,u)
        if not info:return None
        lo,hi,var,Z=info
        L=min(u*(hi-z),hi*hi/d+var-z*z)
        if L<0:return 'variance'
        el=max(F(0),rhs/den)
        eu=u*u/(1-2*u)
        if el>min(eu,Z):return 'water-error'
        U=Z-z*z/(1-2*z)
        if U<0:return 'water-cap'
        key=(a,c,z,u)
        if self.replay is not None and key not in self.replay:return None
        weighted=water_coefficients(d,hi-z,U,u)
        if hi>z:L=min(L,U*(hi-z)/(hi-z+2*U))
        box=(L,Z,el,eu,weighted)
        if self.replay is not None:
            y=self.replay[key]
            assert moving(d,n,b,a,c,z,u,box,y),key
            self.atoms.append((a,c,z,u,y))
            return 'atomic'
        for y in self.candidates[:4]:
            if moving(d,n,b,a,c,z,u,box,y):
                self.atoms.append((a,c,z,u,y))
                return 'atomic'
        y=suggest(d,n,b,a,a,z,z,box)
        if y and moving(d,n,b,a,c,z,u,box,y):
            self.candidates.insert(0,y)
            self.atoms.append((a,c,z,u,y))
            return 'atomic'
        return None


def test(d,n,z):
    h=choose(d,n)
    X=I(d+1-n) if h==n else X_interval(d,h,F(1,n))
    g=Guard(d,n,X)
    trace=[]
    mode=g.certify(F(z),trace=trace)
    print(d,n,z,h,mode,dict(g.stats),'atoms',len(g.atoms),'duals',len(g.candidates),
          [(float(a),float(c)) for tag,a,c in trace if tag=='fail'],flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Disable -O for proof checks')
    for row in sys.argv[1:]:
        d,n,z=row.split(',')
        test(int(d),int(n),z)
