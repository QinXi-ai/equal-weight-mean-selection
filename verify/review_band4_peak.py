"""Use the finite number of positive low labels at a fixed water level."""
from sys import argv
from anchor_rational import F,lo,hi,root
from review_band4_water import Target
from review_band4_cover import branch


def sigma_cap(d,n,b,top):
    c=F(n,d)
    theta=(1-b)/(1-b/n)
    assert 0<theta<c<F(1,2)
    a=2*c+1-2*theta
    w=hi((c-root(c*(1-2*theta)*(c-theta)))/a)
    assert 0<w<theta and 2*c*w-a*w*w-c*theta>=0
    assert c>2*w*w and (1-2*theta)>0
    sig=hi(min((1-b)/(1-2*theta),(1-b/n)*w*w/(c-2*w*w)))
    return theta,w,sig


class Sharp(Target):
    sharp=True

    def preliminary(self):
        d,n=self.pair
        R,S,x,z=self.args
        b,t=self.b,self.top
        branch(d,n,b,t)
        print('target',d,n,R,S,x,z,b,t,self.E,flush=True)
        if n*2>=d:
            print('FAIL preliminary',d,n,'ratio',flush=True)
            return False
        mu=F(1,n)
        beta=t/n
        theta,w,sig=sigma_cap(d,n,b,t)
        J=lo((1-(mu/(2*b-mu))**2)/4)
        eta=1-b
        g=max(eta,sig)
        checks=dict(region=F('.75')<=x<z<=F('.98'),price=0<self.E<2*(1-beta),
            budget=b*n>=F(5,2) and b>mu and mu/(b-mu)<F(7,10),
            fraction=theta<F(2,5),support=theta<=F(n,d+1),
            diagonal=beta+g*g<b*b,range=3*b>1+sig,peak=(eta+sig)**2<4*b*b*J)
        bad=[k for k,v in checks.items() if not v]
        if bad:
            print('FAIL preliminary',d,n,bad,flush=True)
            return False
        print('PASS finite peak',d,n,'theta',hi(theta),'w',w,'sigma',sig,'J',J,flush=True)
        return True


def run(d,n,width,mode):
    target=Sharp(d,n)
    if not target.preliminary():return False
    if mode=='peak':return True
    data=target.water(width)
    if data is None:return False
    if not data or mode=='water':return True
    assert mode=='small' and d>=64
    return target.small(data)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    mode,width=argv[1],F(argv[2])
    assert mode in ('peak','water','small','double')
    if mode=='double':
        Sharp.sharp=2
        mode='water'
    pairs=[tuple(map(int,p.split(','))) for p in argv[3:]]
    passed=[pair for pair in pairs if run(*pair,width,mode)]
    print('completed',mode,len(passed),'of',len(pairs),passed,flush=True)
    if not pairs or len(passed)<len(pairs):raise SystemExit(1)
