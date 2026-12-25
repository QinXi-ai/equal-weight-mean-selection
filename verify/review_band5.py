"""Water profile for the residual sector 5 <= r <= 6, .787 <= z <= .856."""
from collections import Counter
from functools import lru_cache,partial
from sys import argv
from anchor_rational import F,lo,hi,root,sqrt
import review_band7 as old
from review_band6_anchor import anchor as original_anchor

anchor=partial(original_anchor,support=True)


xmin=F('.787')
zmax=F('.856')
low=F('.4')
minimum=old.minimum
half=F(1,2)
quarter=F(1,4)
limits=dict(zip(old.fields,map(F,'.4 .06 .18 .16 .74 .44 .48 .28 .4 .48 1.3 .99'.split()),
                strict=True))


@lru_cache(20000)
def raw_branch(a,h,z):
    assert F(1,6)<=a<=h<=F(1,5) and xmin<=z<=zmax
    y=F('.63')-F('.58')*a+z*(F('.121')-a/5)/(1-(F('.86')-F('1.6')*a)*z)
    y=F((1000*y+half)//1,1000)
    k=h*h/2
    l,r=y-k,y+k
    assert F('.60')<=l<=r<=F('.72')
    assert 25*l>3 and r*zmax<1 and 2*r*h<1
    A=1+a**3
    def rad(p):
        D=A-2*a*p
        return p*D*((1-a*p)*(1-z*p)+p*D*z*z*a*a/4)
    q=sqrt(rad(y))
    def major(p):
        return (p*p-a+p*z*a*(A-2*a*p)/2+(rad(p)+q*q)/(2*q))/(p-a*a)
    b2=-A*(a+z)-2*a+A*A*z*z*a*a/4
    b3=A*a*z+2*a*(a+z)-A*a**3*z*z
    b4=-2*a*a+a**4*z*z
    assert b3>=0>=b4
    curvature=2-2*z*a*a+(b2+3*b3*l+6*b4*r*r)/q
    return hi(max(major(l),major(r))+max(0,-curvature)*k*k/(2*(l-a*a)))


@lru_cache(20000)
def branch(a,h,z):
    return min(raw_branch(a,h,z),hi(1/z-a*a))


def preliminary():
    a,h=F(1,6),F(1,5)
    x,z,l,r=xmin,zmax,F('.60'),F('.72')
    D=1-2*a*l+h**3
    W=(1-a*l)*(1-x*l)+r*D*z*z*h*h/4
    assert 0<D<=1 and 0<W<=1
    assert -2*l+3*h*h<0 and 1-r*z-h*z*z*D/2>0
    assert h*sqrt(r*D*W)<l*(1-h*r-r*D*z*h*h/2)
    emax=(r+z*h*D/2+sqrt(D*W/l))/(1-h*h/l)
    assert -1+r*z*D/2+2*h*emax<0
    pts=[a+(h-a)*i/32 for i in range(33)]
    eta=hi(max(u*branch(v,u,x) for v,u in zip(pts,pts[1:])))
    E=branch(a,h,x)
    beta=z*h*h
    b=1-eta
    theta=eta/(1-beta)
    sig=eta/(1-2*theta)
    J=lo((1-(beta/(2*b-beta))**2)/4)
    assert E<2*(1-beta)
    assert b>F('.74') and theta<F('.26') and b>beta
    assert beta+sig**2<b*b and 2*(1-theta)**2>=1 and 3*b>1+sig
    assert (eta+sig)**2<4*b*b*J
    print('PASS preliminary 5-6 restricted',dict(eta=eta,E=E,theta=hi(theta),
          split=lo(2*(1-theta)**2),sig=hi(sig),J=J,emax=hi(emax)),flush=True)


def verify(R=5,end=6,left=xmin,right=zmax,width=None,limit=200000):
    R,end,left,right=map(F,(R,end,left,right))
    assert 5<=R<end<=6 and xmin<=left<right<=zmax
    if width is not None:
        width=F(width)
        assert width>0
    start,stop=1/end,1/R
    todo=[(start,stop,left,right,l,r,0) for l,r in ((F(0),low),(low,F(2)))]
    n=skip=depth=0
    volume=F(0)
    caps={}
    issues=Counter()
    save=old.branch,old.low0,old.caps0,old.anchor
    try:
        old.branch,old.low0,old.caps0,old.anchor=branch,low,limits,anchor
        while todo:
            a,h,x,z,l,r,d=todo.pop()
            size=(16*(h-a),z-x,(r-l if l>=low else F(0)))
            ans=old.assess(a,h,x,z,l,r,width is not None and max(size)<=width,
                           minH=F(1),sharpen_u=True)
            if isinstance(ans,dict) and (not ans or width is None or max(size)<=width):
                n+=1
                skip+=int(not ans)
                volume+=(h-a)*(z-x)*(r-l)
                depth=max(depth,d)
                for k,v in ans.items():
                    fun=min if k in minimum else max
                    caps[k]=fun(caps.get(k,v),v)
                continue
            issues[ans if isinstance(ans,str) else 'width']+=1
            if d>=57 or n>limit:
                print('FAIL profile',ans if isinstance(ans,str) else 'width',
                      tuple(float(t) for t in (a,h,x,z,l,r)),d,n,issues,flush=True)
                return None
            idx=2*max(range(3),key=size.__getitem__)
            prev=(a,h,x,z,l,r)
            mid=(prev[idx]+prev[idx+1])/2
            for vals in [(prev[idx],mid),(mid,prev[idx+1])]:
                todo.append(prev[:idx]+vals+prev[idx+2:]+(d+1,))
    finally:
        old.branch,old.low0,old.caps0,old.anchor=save
    assert volume==(stop-start)*(right-left)*2
    print('PASS profile',R,end,left,right,width,'leaves',n,'excluded',skip,'depth',depth,
          'volume',volume,flush=True)
    if caps:
        caps.update(x=left,z=right,etaR=branch(start,stop,left),scale=F(5))
        assert all(hasattr(v,'numerator') and hasattr(v,'denominator') for v in caps.values())
        print('outward millionths',{k:int(v*10**6//1 if k in minimum else -((-v*10**6)//1))
                                    for k,v in caps.items()},flush=True)
    return caps


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    preliminary()
    if verify(*argv[1:]) is None:raise SystemExit(1)
