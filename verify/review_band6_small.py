"""Small-variance branch on the residual sector for r between 6 and 7."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from sys import argv
import review_band6 as profile
import review_local_small10 as old


def exact(q):
    return F(int(q.numerator),int(q.denominator))


@lru_cache(8192)
def branch(a,h,x):
    return exact(profile.branch(profile.F(a),profile.F(h),profile.F(x)))


def verify(data,R,end,left,right,nominal,actual,rate=F('.29')):
    R,end,left,right,nominal,actual,rate=map(F,(R,end,left,right,nominal,actual,rate))
    c={k:exact(v) for k,v in data.items()}
    assert 6<=R<end<=7 and F('.764')<=left<right<=F('.819')
    amax=(old.up(1+c['etaR']**2/(c['U']*left))-1)/2
    c['e']=min(c['e'],old.ceil((1+amax)*c['S']/2))
    assert nominal>0 and actual>=nominal and 0<=rate<1 and 0<c['e']<1
    assert actual**2*(1-rate*c['e'])>=nominal**2*(1-old.fall*c['e'])
    delta=c['defect']/R**2
    H=max(F(2),c['H']*R)
    k=old.k
    assert c['etaR']/(1-right/R**2)<2
    assert max(c['peak'],c['V'])-F(1,4)+delta<F('10.5')
    assert c['tau']<1 and 0<delta<F(1,4)
    q=1/(4*k)-1
    for d in (F(1,2)-2*k,F(1,2)):
        assert F(1,4)-k-q*(F(1,2)-d)**2>=4*delta*d
    goal=4*k*(1-1/(2*H))
    start=((1/end,1/R),(left,right),(c['T'],F(2)),(F(0),F('10.5')))
    def volume(b):
        return prod(v-u for u,v in b)
    todo=[(start,0)]
    seen=passed=excluded=depth=0
    total=F(0)
    Pmin,Mmax,Wmax=F(10**6),F(0),F(0)
    saved=old.branch
    try:
        old.branch=branch
        while todo:
            b,d=todo.pop()
            seen+=1
            a,h,x,z,l,v,B0,B1=(t for pair in b for t in pair)
            val=old.box(a,h,x,z,l,v,B0,B1,c,nominal,goal)
            if val is not None:
                depth=max(depth,d)
                total+=volume(b)
                if val:
                    P,M,W=val
                    assert all(isinstance(t,F) for t in val)
                    Pmin=min(Pmin,P)
                    Mmax=max(Mmax,M)
                    Wmax=max(Wmax,W)
                    passed+=1
                else:excluded+=1
                continue
            if d>=54 or seen>=100000:
                print('FAIL small',R,end,nominal,actual,'depth',d,'seen',seen,
                      tuple(round(float(t),8) for p in b for t in p),flush=True)
                return False
            sizes=(8*(h-a),F('.7')*(z-x),v-l,F('.3')*(B1-B0)/(B1+F('.06')))
            i=max(range(4),key=sizes.__getitem__)
            low,high=b[i]
            mid=(low+high)/2
            for pair in ((low,mid),(mid,high)):
                todo.append((b[:i]+(pair,)+b[i+1:],d+1))
    finally:
        old.branch=saved
    assert total==volume(start) and passed and seen+1==2*(passed+excluded)
    assert Pmin>=1 and 0<Mmax<1 and 0<Wmax<goal
    print('PASS small',R,end,left,right,nominal,actual,rate,'e',c['e'],
          'leaves',passed+excluded,'excluded',excluded,'depth',depth,'volume',total,
          'goal',goal,'H',H,flush=True)
    print('outward millionths',{'T0':int(Pmin*10**6//1),'M/T':-int((-Mmax*10**6)//1),
          'W/D':-int((-Wmax*10**6)//1)},flush=True)
    return True


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    profile.preliminary()
    r,s,x,z,wd=argv[1:6]
    data=profile.verify(r,s,x,z,wd)
    assert data
    tests=argv[6:] or ['.18','.17','.16','.15']
    good=[verify(data,r,s,x,z,t,'.185') for t in tests]
    if not any(good):raise SystemExit(1)
