"""Special-count certificates based directly on the clipped water moment."""
from fractions import Fraction as F
from functools import lru_cache
from finite_bridge_count_dp import UNIT, floor, minimize, partitions, target


@lru_cache(maxsize=256)
def thresholds(d,n,t,u,z,e,k,s,need):
    assert 0<t<u<z<F(1,2) and e>0 and k>0 and s>=0 and need>=1
    groups=list(partitions(t,u))
    points={l for data in groups for l,p in data}
    left,right=None,None
    for i in range(1,65):
        a=t*F(i,64)
        slope=(1-2*a)**2*(e+s)/k-2*a*(1-a)
        intercept=a*a
        if intercept+slope*z<=0:continue
        prices={l:floor(min((l-a)**2/(1-2*l),intercept+slope*l,intercept+slope*z))
                for l in points}
        assert all(y>=0 for y in prices.values())
        cost=max(minimize([(prices[l],p) for l,p in data],need) for data in groups)
        fixed=n*((1-2*a)**2*e/k-2*a*(1-a))+d*intercept-F(cost,UNIT)
        # Exclusion holds when fixed-slope*A < 0.
        if slope==0:
            if fixed<0:return F(n+1),F(-1)
            continue
        point=fixed/slope
        if slope<0 and (left is None or point>left):left=point
        if slope>0 and (right is None or point<right):right=point
    return left,right


def sufficient(g,a,c):
    cap=target(g.d,g.M,g.K)
    left,right=thresholds(g.d,g.n,g.t,g.second,g.z,g.e,g.k,g.coarse,cap+1)
    return ((left is not None and c<left) or (right is not None and a>right))
