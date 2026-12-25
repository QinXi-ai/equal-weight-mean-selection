"""Preliminary and small-variance tests for one exact (d,n) in bands four or five."""
from collections import Counter
from sys import argv
from anchor_rational import F,lo,hi,sqrt
from review_band5_exact import branch_range
from review_band5 import anchor
import review_band5_small as local
import review_band7 as water


def cube_range(d,scale=10000):
    a,b=3*scale,6*scale
    assert a**3<=d*scale**3<b**3
    while b-a>1:
        m=(a+b)//2
        if m**3<=d*scale**3:a=m
        else:b=m
    return F(a,scale),F(b,scale)


class Target:
    sharp=False

    def __init__(self,d,n):
        self.pair=d,n
        assert (27 if self.sharp else 64)<=d<216 and 3<=n<d
        self.band=3 if d<64 else 4 if d<125 else 5
        R,S=cube_range(d)
        x,z=lo(R**2/n),hi(S**2/n)
        assert R**3<=d<S**3 and (x*n)**3<=d*d<=(z*n)**3
        self.args=R,S,x,z
        self.b,self.top=branch_range(d,n)
        self.E=hi((1-self.b)*S)

    def preliminary(self):
        d,n=self.pair
        R,S,x,z=self.args
        b=self.b
        eta=1-b
        beta=self.top/n
        theta=eta/(1-beta)
        assert theta<F(1,2)
        sig=eta/(1-2*theta)
        mu=F(1,n)
        J=lo((1-(mu/(2*b-mu))**2)/4)
        region=F('.78')<=x<z<=F('.94') if self.band==4 else F('.787')<=x<z<=F('.856')
        checks=dict(region=region,price=0<self.E<2*(1-beta),
            budget=b*n>=F(5,2) and b>mu and mu/(b-mu)<F(7,10),
            fraction=theta<F(2,5),split=2*(1-theta)**2>=1,
            diagonal=beta+sig**2<b*b,range=3*b>1+sig,peak=(eta+sig)**2<4*b*b*J)
        bad=[k for k,v in checks.items() if not v]
        print('target',d,n,R,S,x,z,self.b,self.top,self.E,flush=True)
        if bad:
            print('FAIL preliminary',d,n,bad,flush=True)
            return False
        print('PASS preliminary',d,n,'theta',hi(theta),'sigma',hi(sig),'J',J,flush=True)
        return True

    def water(self,width=F('.0125')):
        R,S,x,z=self.args
        a,h=1/S,1/R
        assert 0<width<1
        prev=water.branch,water.anchor,water.caps0,water.low0
        caps={}
        stats=Counter()
        depth=leaves=excluded=0
        total=F(0)
        todo=[(F(0),F(2),0)]
        try:
            water.branch=lambda *args:self.E
            water.anchor=anchor
            water.low0=F('.25')
            water.caps0={}
            while todo:
                l,r,q=todo.pop()
                test=water.assess(a,h,x,z,l,r,r-l<=width,minH=F(1),sharpen_u=True,
                                  fixed=(self.pair[1],self.b,self.top),mate=self.sharp)
                if isinstance(test,dict) and (not test or r-l<=width):
                    total+=r-l
                    depth=max(depth,q)
                    leaves+=1
                    excluded+=int(not test)
                    for k,v in test.items():
                        fun=min if k in water.minimum else max
                        caps[k]=fun(caps.get(k,v),v)
                    continue
                stats[test if isinstance(test,str) else 'width']+=1
                if q>=45 or leaves>=12000:
                    print('FAIL fixed water',self.pair,test,l,r,q,leaves,stats,flush=True)
                    return None
                m=(l+r)/2
                todo.extend(((l,m,q+1),(m,r,q+1)))
        finally:water.branch,water.anchor,water.caps0,water.low0=prev
        assert total==2 and 1+sum(stats.values())==leaves and depth<=45
        print('PASS fixed water',self.pair,'leaves',leaves,'excluded',excluded,
              'depth',depth,'length',total,flush=True)
        if not caps:return {}
        caps.update(x=x,z=z,etaR=self.E,scale=F(self.band))
        print('outward millionths',{k:int(v*10**6//1 if k in water.minimum else -((-v*10**6)//1))
                                    for k,v in caps.items()},flush=True)
        return caps

    def small(self,data,nominal=F('.16'),actual=F('.185'),rate=F('.29')):
        old=local.branch
        try:
            local.branch=lambda *args:local.exact(self.E)
            return local.verify(data,*map(local.exact,self.args),*map(local.exact,(nominal,actual,rate)),
                                fixed=self.pair)
        finally:local.branch=old


def run(d,n,width,mode):
    target=Target(d,n)
    if not target.preliminary():return False
    data=target.water(width)
    if data is None:return False
    if not data or mode=='water':return True
    assert mode=='small'
    return target.small(data)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    results=[]
    for p in argv[3:]:
        d,n=map(int,p.split(','))
        results.append(run(d,n,F(argv[2]),argv[1]))
    if not results or not all(results):raise SystemExit(1)
