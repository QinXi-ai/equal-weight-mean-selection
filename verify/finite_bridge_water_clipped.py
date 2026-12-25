"""Tangent bound on the clipped water energy, including multiple high tails."""
from fractions import Fraction as F
from finite_bridge_joint import Guard as Joint
from universal_geom_spread import root_advance


def coefficients(g,u,t,s):
    assert 0<=t<F(1,2) and s>=0 and 0<u<F(1,2)
    v=g.g(t)
    slope=v-g.k*t/(1-2*t)**2
    bias=t*(v-slope)
    K=g.e-g.g(u)
    if s+g.g(u)<0:
        denom=bias+(slope+s)*u
        if denom<=0:return
        K=max(K,u*(s+v)**2/denom)
    return K,v,slope,bias


def improve(g,a,c,z,u,old):
    if not old or g.coarse+g.g(u)>=0:return old
    lo,hi,var,Z=old
    s=g.coarse
    center=(lo+hi)/(2*g.d)
    for frac in (F(1),F(15,16),F(7,8),F(3,4),F(1)):
        t=F(round(65536*center*frac),65536)
        data=coefficients(g,u,t,s)
        if not data:continue
        K,v,slope,bias=data
        def row(A,H,J,P):
            return (A+H,(2*v-K)*A+J,
                    P+(K*slope-v*v)*(g.n-A)+g.d*K*bias)
        s=max(root_advance(s,[row(A,*p) for A in (a,c)]) for p in g.terms)
        if s+g.g(u)>=0:break
    if s<=g.coarse:return old
    ratio=max(F(1),g.k*u/((1-2*u)*(g.e+s)))
    Z=min(Z,ratio*(g.e*hi-a*s)/g.k)
    if Z<lo*lo/(g.d-2*lo):return ()
    var=min(var,(Z-lo*lo/(g.d-2*lo))*(1-2*lo/g.d)**2)
    info=lo,hi,var,Z
    if s+g.g(u)>=0:
        return g.optimize(a,c,u,(),*info,s)
    return info


class Guard(Joint):
    def dispersion_info(self,a,c,z,u):
        return improve(self,a,c,z,u,super().dispersion_info(a,c,z,u))
