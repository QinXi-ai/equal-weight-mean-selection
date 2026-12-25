"""An edge correction of rank two on up to six adjacent integer layers.

Only explicitly checked rational inequalities accept a box. Approximate
choices of parameters are hints, and do not enter the certificate.
"""
from collections import Counter
from csv import reader
from functools import lru_cache
from itertools import product
from math import floor,ceil,sqrt as fsqrt
import os
from universal_geom_four import (Four,Shape,ROWS,F,HALF,ZERO,ONE,lo,hi,
                                 sqrt,root,quartic_root)

native_hint=None
native_linear=None
native_screen=None
native_trace=None
native_mix=None
native_extra=None
ROTATIONS=(12,15,10,18,8,20,6,22,4,24,2,26,0,28,-2,30,
           11,13,14,16,17,19,7,9,21,23,25,27,5,3,1,32)
SKEW_LEVELS=(10,14,6,18,2,12,8,16,4,20,0,22,-2,24,15,11,9,13,7,17,5)
SKEW_SIGNS=((85,1,-1),(70,-1,1),(95,1,-1),(90,-1,1),
            (80,1,1),(60,1,-1),(95,1,1))
SKEW_GRID=tuple((k,c,a,b) for k in SKEW_LEVELS for c,a,b in SKEW_SIGNS)
if os.environ.get('COLT_GEOM_HINT'):
    from ctypes import CDLL,c_double,c_int,POINTER
    hint_dll=CDLL(os.path.abspath(os.environ['COLT_GEOM_HINT']))
    native_trace=getattr(hint_dll,'traceversion',None)
    native_mix=getattr(hint_dll,'mixversion',None)
    native_extra=getattr(hint_dll,'extraversion',None)
    native_hint=hint_dll.candidate
    native_hint.argtypes=[POINTER(c_double),c_int,c_int,c_double,c_double,c_double,c_double]
    native_hint.restype=c_int
    native_linear=getattr(hint_dll,'linear',None)
    if native_linear:
        native_linear.argtypes=[POINTER(c_double),c_int,c_int,c_double,c_int]
        native_linear.restype=c_int
    native_screen=getattr(hint_dll,'screening',None)
    if native_screen:
        native_screen.argtypes=[POINTER(c_double),POINTER(c_double),POINTER(c_double),
                                c_int,c_int,c_int,c_double,c_int,POINTER(c_int)]
        native_screen.restype=c_int
        KNOBS=(c_double*(4*len(ROTATIONS)))(*(x for i in ROTATIONS
                                             for x in (i/10,0,0,0)))
        SKEW_KNOBS=(c_double*(4*len(SKEW_GRID)))(*(x for i,c,a,b in SKEW_GRID
                                                   for x in (i/10,c/100,a,b)))


def trial_grid(hints,p,v,d,m,weights,ranges,theta=None,omega=None,offset=None):
    skew=theta is not None
    grid=SKEW_GRID if skew else ROTATIONS
    if not native_screen or not hints.use_native:return grid
    if not skew:theta=omega=(0.,0.,0.)
    args=(c_double*19)(p,v,d,m,*weights,*theta,*omega,
                       *(k for pair in ranges for k in pair))
    hits=(c_int*len(grid))()
    used=native_screen(hints.pack,args,SKEW_KNOBS if skew else KNOBS,
                       len(grid),skew,hints.separate,offset or 0.,offset is not None,hits)
    return tuple(grid[hits[i]] for i in range(used))


def maxabs(a,b):
    return max(abs(a),abs(b))


def minabs(a,b):
    return max(a,-b,0)


def roundq(z,d=4096):
    return F(round(z*d),d)


def raw_kernel(s,k0,k1,L,A,B,exact=True,debug=False,first=None):
    # Write the second column as A*f + B*(h-f).
    # A is the central value and the outward rounding error on A and B
    # is absorbed by separate numerator and denominator intervals.
    if k1>k0 and getattr(s,'separate',False):
        return all(raw_kernel(s,k,k,L,A,B,exact,debug,first)
                   for k in range(k1,k0-1,-1))
    if not exact and native_hint and s.use_native:
        return bool(native_hint(s.pack,k0,k1,L,A,B,1. if first is None else first))
    if exact:
        n1,n2=A
        r1,r2=B
        zero,one,half=ZERO,ONE,HALF
        rt=sqrt
    else:
        n1=n2=A
        r1=r2=B
        zero,one,half=0.,1.,.5
        rt=fsqrt
    if first is None:
        e0=e1=L-1
    elif exact:
        e0,e1=L-first[1],L-first[0]
    else:
        e0=e1=L-first
    C=s.C
    base=s.B
    b=base+min(0,e0*C)
    if b<=0 or k0<=4 or k1*s.x>=half:
        return False
    d1=n1-r2
    d2=n2-r1
    w=C*maxabs(d1,d2)/b
    S=b-w*C*maxabs(d1,d2)
    stop=s.Bhi+max(0,e1*C)
    if S<=0:
        return False
    gain0=max(abs(L),maxabs(L+e0*2*s.x/(1-2*s.x),L+e1*2*s.x/(1-2*s.x)))
    gain1=max(maxabs(n1,n2),maxabs(n1+2*s.x*d1/(1-2*s.x),
                                     n2+2*s.x*d2/(1-2*s.x)))
    ey=((gain0+w*gain1)/S)**2*s.energy
    et=((gain1+w*gain0)/S)**2*s.energy
    zl,zu=zero,zero
    ml,mu=one,zero
    dm=one
    M=zero
    for x0,x1,h0,h1 in s.parts:
        # Centered f-h = 2X h/(1-2X)-2c(1-X)/(1-2X).
        q=2*x1/(1-2*x1)
        el=min(zero,q*h0)-2*C*(1-x1)/(1-2*x1)
        eu=max(zero,q*h1)
        al,au=min(L*h0,L*h1),max(L*h0,L*h1)
        al+=min(e0*el,e0*eu,e1*el,e1*eu)
        au+=max(e0*el,e0*eu,e1*el,e1*eu)
        bl=min(n1*h0,n1*h1,n2*h0,n2*h1)+min(d1*el,d1*eu,d2*el,d2*eu)
        bu=max(n1*h0,n1*h1,n2*h0,n2*h1)+max(d1*el,d1*eu,d2*el,d2*eu)
        da=w*maxabs(bl,bu)
        db=w*maxabs(al,au)
        yl=1+(al-da)/(S if al<da else stop)
        yu=1+(au+da)/(S if au>-da else stop)
        tl=(bl-db)/(S if bl<db else stop)
        tu=(bu+db)/(S if bu>-db else stop)
        high=k1*x1*yu
        if yl<=maxabs(tl,tu) or high>=half:
            return False
        M=max(M,high)
        low=k0*x0*yl
        a=max(zero,-tl)/yl
        b=max(zero,tu)/yl
        zl=min(zl,-a/(1-high*(1-a*a)))
        zu=max(zu,b/(1-high*(1-b*b)))
        ml=min(ml,low*(1-max(a,b)**2))
        mu=max(mu,high*(1-(minabs(tl,tu)/yu)**2))
        dm=min(dm,yl-k1*x1*(yl*yl-minabs(tl,tu)**2))
    if M>half*(1-M/k0):
        return False
    ez=(k1-1)*et/dm
    if ez>=1:
        return False
    dev=2*rt(s.var*ey)
    low=max(zero,k0*(one/s.d-dev-s.x*et))
    high=min(M,k1*(one/s.d+dev+s.v2+s.x*ey))
    if low>high:
        return False
    T=k0*(1-high)/(1-high/k0)
    if T<=4:
        return False
    osc=1/(1-mu)-1/(1-ml)
    ym=max(1/(1-mu)-1/(1-low),1/(1-high)-1/(1-ml))
    ca=(1-one/k1)*(1-low/k1)/(1-ez)
    cb=(1-one/k1)*(1-low)
    powT=T*(quartic_root(T) if exact else T**.25)
    if debug:
        print('layer',k0,k1,'L',float(L),'Zlo,Zhi,E,rho',
              *(float(v) for v in (zl,zu,ez,mu)))
    mass=s.kernel_factor(k0,k1)
    for a,b,p,c,K in (ROWS if exact else FLOAT_ROWS):
        if cb*osc**2*max(mass,one*K/k0)>c*(1-4/T):
            continue
        coeff=a+b/powT
        mid=min(coeff*zu/(5+coeff),max(coeff*zl/(5+coeff),(zu+zl)/2))
        radius=ca*max(zu-mid,mid-zl)**2+cb*ym*ym/k0
        if coeff*radius+5*ca*mid*mid+p*ez/((1-ez)*T)<=1:
            return True
    return False


FLOAT_ROWS=tuple(tuple(float(v) for v in row) for row in ROWS)
MORE_ROWS=ROWS+((F(7,5),F(183,20),F(7,4),F(3,20),12),
                (F(4,3),F(19,2),F(17,10),F(1,16),12))
MORE_FLOAT=tuple(tuple(float(v) for v in row) for row in MORE_ROWS)


class Hint:
    def __init__(self,s):
        self.d=s.d
        self.separate=getattr(s,'separate',False)
        self.trace_bound=getattr(s,'trace_bound',False)
        self.mixed=getattr(s,'mixed',False)
        self.extended=getattr(s,'extended',False)
        self.use_native=not self.trace_bound or bool(native_trace)
        for key in ('B','Bhi','C','x','energy','var','v2'):
            setattr(self,key,float(getattr(s,key)))
        self.parts=[tuple(float(t) for t in row) for row in s.parts]
        if native_hint:
            data=[self.B,self.Bhi,self.C,self.x,self.energy,self.var,self.v2,
                  -self.d if self.trace_bound else self.d,len(self.parts),
                  *(v for r in self.parts for v in r)]
            self.pack=(c_double*len(data))(*data)

    def kernel_factor(self,k0,k1):
        if k0!=k1 or k0>=self.d or not self.trace_bound:return 1.
        return min(1.,1-k0/self.d+min(1/k0,.5/k0+1/(self.d-k0)))

    def possible(self,k0,k1,lam):
        # A fast parameter choice. Actual acceptance calls Shape.check.
        use_mix=self.mixed and lam>=0
        if (native_linear and self.use_native and (not use_mix or native_mix)
                and (not self.extended or native_extra)):
            flags=int(self.separate)+2*int(use_mix)+4*int(self.extended)
            return bool(native_linear(self.pack,k0,k1,lam,flags))
        if k1>k0 and self.separate:
            return all(self.possible(k,k,lam) for k in range(k1,k0-1,-1))
        M=k1*self.x
        D=self.B+2*min(0,lam*self.C)
        if M>=.5 or D<=0 or k0<=4:
            return False
        Dhi=self.Bhi+2*max(0,lam*self.C)
        gain=maxabs(1+lam,1+lam/(1-2*self.x))/D
        e=gain**2*self.energy
        zl,zu,ml,mu,dm,R=0.,0.,1.,0.,1.,0.
        if use_mix:bins=[]
        for y,x,l,h in self.parts:
            a=1+lam/(1-2*y)
            b=1+lam/(1-2*x)
            cost=-2*lam*self.C*(1-x)/(1-2*x)
            rl=min(a*l,a*h,b*l,b*h)+min(0,cost)
            ru=max(a*l,a*h,b*l,b*h)+max(0,cost)
            rl/=D if rl<0 else Dhi
            ru/=D if ru>0 else Dhi
            if rl<=-.5 or k1*x*(1+ru)>=1-self.x:return False
            m=k1*x
            if use_mix:bins.append((k0*y,m,rl,ru))
            R=max(R,-rl)
            cm=min(m,(1+ru)/(2*(1+2*ru)))
            if cm*(1+ru-cm*(1+2*ru))>.5*(1-self.x):return False
            low=1-m+(1-2*m)*rl
            high=1-m+(1-2*m)*ru
            dm=min(dm,low)
            zl=min(zl,rl/low)
            zu=max(zu,ru/high)
            ml=min(ml,k0*y*(1+2*rl)/(1+rl))
            mu=max(mu,m*(1+2*ru)/(1+ru))
        ez=(k1-1)*e/dm
        if R>0:
            a=1-M
            b=1-2*M
            ez=min(ez,(k1-1)*e*a/((a-b*R)*(a+b*e/R)))
        if mu>=1 or ez>=1:return False
        bl=max(0,k0*(1/self.d-2*fsqrt(self.var*e)))
        bh=min(M,k1*(1/self.d+self.v2+2*fsqrt(self.var*e)))
        if bl>bh:return False
        T=k0*(1-bh)/(1-bh/k0)
        if T<=4:return False
        osc=1/(1-mu)-1/(1-ml)
        ym=max(1/(1-mu)-1/(1-bl),1/(1-bh)-1/(1-ml))
        ca=(1-1/k1)*(1-bl/k1)/(1-ez)
        cb=(1-1/k1)*(1-bl)
        mass=self.kernel_factor(k0,k1)
        for a,b,p,c,K in (MORE_FLOAT if self.extended else FLOAT_ROWS):
            if cb*osc**2*max(mass,K/k0)>c*(1-4/T):continue
            f=a+b/T**1.25
            mid=min(f*zu/(5+f),max(f*zl/(5+f),(zu+zl)/2))
            radius=ca*max(zu-mid,mid-zl)**2+cb*ym*ym/k0
            if f*radius+5*ca*mid*mid+p*ez/((1-ez)*T)<=1:return True
        if use_mix and k0==k1:
            return shear(bins,k0,ml,mu,bl,bh,T,ez,mass,False,self.extended)
        return False

    def proposal(self,k0,k1,sign):
        low,high=0,16*256
        while high-low>1:
            mid=(low+high)//2
            if self.possible(int(k0),int(k1),sign*mid/256):
                low=mid
            else:
                high=mid
        return F(low,256)


def reference(p,v,d,m):
    z=v+(p-m)**2
    pi=((z-p+m)/2,1-z,(z+p-m)/2)
    if not (min(pi)>0 and p>4 and d>0):
        return None
    k=(m-1,m,m+1)
    w=tuple(x*y for x,y in zip(pi,k))
    J=p*(p-1)+v
    theta=tuple(x*(y-1)/J for x,y in zip(w,k))
    omega=tuple((p*x-y)/d for x,y in zip(theta,w))
    return w,theta,omega


def slopes(p,v,d,m,w,L0):
    # Enforce sum w L = p-d and sum (k-1)w L = J.
    G=p-d
    J=p*(p-1)+v
    H=J-(m-1)*G
    L=((G-H-w[1]*L0)/(2*w[0]),L0,(G+H-w[1]*L0)/(2*w[2]))
    s=sum(x*z*z for x,z in zip(w,L))
    C=(w[2]*L[2]**2-w[0]*L[0]**2-(w[2]-w[0])*s/p)/(2*d*J/p)
    Q=(s-2*C*G)/p
    return L,C,Q


def rotated(L,C,Q,exact=True):
    if Q<=0 or L[0]**2-2*C*L[0]-Q<=0:
        return None
    if not exact:
        N=fsqrt(C*C+Q)
        return [(t,(C*t+Q)/N,(t-C)/N) for t in L]
    N=root(C*C+Q)
    N1=sqrt(C*C+Q)
    if not N:
        return None
    def bound(x):
        return lo(min(x/N,x/N1)),hi(max(x/N,x/N1))
    return [(t,bound(C*t+Q),bound(t-C)) for t in L]


class Rotate(Four):
    combined=False

    def __init__(self,*args):
        super().__init__(*args)
        self.records=lru_cache(maxsize=2000)(self._records)

    def _records(self,*args):
        return list(self.parameters(*args))

    def gap(self,L,U,w,W,alpha,beta,gamma,constant=ONE):
        # Direct polynomial for 1+alpha J-2 beta P+2 gamma D.
        b,n,d=self.b,self.n,self.d
        const=constant-2*gamma*b
        linear=alpha*(b-1)-2*beta+2*gamma*b/n
        c=alpha+2*beta+2*gamma
        p=alpha*(1-b/n)-2*linear/d-c*(1-b/n)/d-2*alpha*(1-b)
        q=linear-2*const/d+c*(1-b)
        result=ONE
        for loss in (w,W):
            a=p-4*alpha*loss/d
            t=q+2*(alpha+c/d)*loss
            if a>0:
                x=min(U,max(L,-t/(2*a)))
            else:
                x=L if a*(L+U)+t>=0 else U
            val=(a*x+t)*x+const-c*loss
            val/=1-2*(L if val>=0 else U)/d
            result=min(result,val)
        return result

    def parameters(self,L,U,w,W,pl,ph,vl,vh,dl,dh,conditional=None):
        # Midpoint values only propose references. They never bound a box.
        t=(L+U)/2
        H=t*self.g(t/self.d)-(w+W)/2
        if conditional:
            p=roundq((pl+ph)/2)
            d=roundq((dl+dh)/2)
            v=(vl+vh)/2
        else:
            p=roundq(t-H)
            d=roundq(H-self.b*(1-t/self.n))
            v=self.b*t*(1-t/self.n)-H*H
        m=round(p)
        if m<=5 or m>=self.n:
            return
        err=(ph-pl)/2
        cuts=(F(3,2)*err+F(1,500),2*err+F(1,100),3*err+F(1,50))
        if self.combined and not conditional:
            cuts=(F(5,4)*err+F(1,1000),2*err+F(1,250),3*err+F(1,100))
        for cut in cuts:
            val=roundq(v-cut)
            R=reference(p,val,d,m)
            if not R:
                continue
            weights,theta,omega=R
            ranges=[]
            for a,r in zip(theta,omega):
                cp0,cp1=min(r*dl,r*dh),max(r*dl,r*dh)
                if a*pl<=cp1:
                    break
                # q = 1+(P-1+V/P)/(1-omega D/(theta P)).
                left=1+(pl-1+vl/ph)/(1-min(cp0/(a*pl),cp0/(a*ph)))
                right=1+(ph-1+vh/pl)/(1-max(cp1/(a*pl),cp1/(a*ph)))
                j,k=int(floor(left)),int(ceil(right))
                if j<5 or j>=k or k>self.n or k-j>3:
                    break
                ranges.append((j,k))
            if len(ranges)!=3:
                continue
            # The raw layer probabilities must have total mass at most one.
            data={j:self.pi(L,U,w,W,j) for a,c in ranges for j in range(a,c)}
            if conditional:
                q0,q1,s0,s1=conditional
                for j in data:
                    bound=data[j]-q1*max(distance(s,j) for s in (s0,s1))
                    data[j]=bound/(1-(q0 if bound>=0 else q1))
            slack=ONE
            for js in product(*(range(a,b) for a,b in ranges)):
                Dweight=sum(r/(j+1) for r,j in zip(omega,js))
                gap=sum(z*data[j]/(j*(j+1)) for z,j in zip(theta,js))
                gap+=2*Dweight*(dl if Dweight>=0 else dh)
                if self.combined and not conditional and gap<F(1,50000):
                    aa=sum(z/(j*(j+1)) for z,j in zip(theta,js))
                    bb=sum(z/(j+1) for z,j in zip(theta,js))
                    gap=max(gap,self.gap(L,U,w,W,aa,bb,Dweight))
                if gap<0:
                    break
                slack=min(slack,gap)
            else:
                yield p,val,d,m,weights,ranges,slack

    def extension(self,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,qbounds,
                  wide,verbose,context):
        if wide:
            return None
        hints=Hint(shape)
        if (hasattr(self,'pivot') and ph-pl<=F(1,3) and
            self.pivot(shape,hints,L,U,w,W,pl,ph,vl,vh,dl,dh)):
            return 'pivot'
        a=hints.proposal(floor(pl)-1,ceil(ph),-1)
        u=hints.proposal(floor(pl),ceil(ph)+1,1)
        for _ in range(3):
            if not a or not u:break
            v0,v1=qbounds(u,-1),qbounds(a,1)
            if not v0 or not v1 or v0[0]<2 or v1[-1]>self.n:break
            c0=hints.possible(*map(int,v0),-float(a))
            c1=hints.possible(*map(int,v1),float(u))
            if c0 and c1:
                if (admissible(a,u,v0,v1) and
                    shape.check(*v0,-a) and shape.check(*v1,u)):
                    return 'layers'
                break
            if not c0:a=hints.proposal(*v0,-1)
            if not c1:u=hints.proposal(*v1,1)
        if vl<F(1,4) or vh>1 or ph-pl>F(1,8):
            return None
        if (hasattr(self,'corners') and
            self.corners(shape,hints,L,U,w,W,pl,ph,vl,vh,dl,dh,context)):
            return 'corner'
        if verbose:
            print('try rotation')
        for p,v,d,m,weights,ranges,slack in self.records(L,U,w,W,pl,ph,vl,vh,dl,dh):
            if verbose:
                print('reference',*(float(x) for x in (p,v,d)),ranges)
            if hasattr(self,'skew'):
                if self.skew(shape,hints,p,v,d,m,weights,ranges,slack,
                             L,U,pl,ph,vl,vh,dl,dh,context,verbose):
                    return 'skew'
            fp,fv,fd=float(p),float(v),float(d)
            fw=tuple(map(float,weights))
            for i in trial_grid(hints,fp,fv,fd,m,fw,ranges):
                ls,c,q=slopes(fp,fv,fd,m,fw,i/10)
                data=rotated(ls,c,q,False)
                if not data or hints.x*(1+8*abs(c)/q+9*hints.x/q)>1:
                    continue
                if not all(raw_kernel(hints,*bounds,*a,exact=False)
                           for bounds,a in zip(ranges,data)):
                    continue
                ls,c,q=slopes(p,v,d,m,weights,F(i,10))
                data=rotated(ls,c,q)
                if not data or shape.x*(1+8*abs(c)/q+9*shape.x/q)>1:
                    continue
                if all(raw_kernel(shape,*bounds,*a,debug=verbose)
                       for bounds,a in zip(ranges,data)):
                    return 'rotate'
        return None


def distance(x,j):
    k=floor(x)
    return (k-j)*(k-j-1)+2*(k-j)*(x-k)


def scale_interval(x0,x1,y0,y1):
    terms=(x0*y0,x0*y1,x1*y0,x1*y1)
    return min(terms),max(terms)


class Conditional(Rotate):
    split_max=False
    minimum_limit=F(1,10)

    def extension(self,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,qbounds,
                  wide,verbose,context):
        mode=super().extension(shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,
                               qbounds,wide,verbose,context)
        if mode or wide or ph-pl>F(1,8):
            return mode
        x,y,z,loss_min,hl,hu=context
        if z-y>F(1,25) or loss_min<=0 or y>self.minimum_limit:
            return None
        inputs=(shape,L,U,w,W,pl,ph,vl,vh,dl,dh,verbose,context)
        result=self.trial(*inputs,ZERO,x)
        if result or not self.split_max:
            return result
        lower=L/self.d
        for r in (F(2,3),F(9,10),ONE):
            upper=L/self.d+r*(x-L/self.d)
            if not self.trial(*inputs,lower,upper):
                return None
            lower=upper
        return 'split-condition'

    def trial(self,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,verbose,context,xmin,x,
              largest=False):
        _,y,z,loss_min,hl,hu=context
        b,n,d,k=self.b,self.n,self.d,self.k
        beta=b/n
        # Recompute shape bounds after conditioning on a minimum target.
        if largest:
            low,low_hi=y,z
            y,z=xmin,x
            loss_min=k*max(ZERO,y-U/d)**2/((1-2*U/d)**2*(1-2*y))
        l=L-z
        u=U-y
        if l<=4:
            return None
        tl,tu=l/(d-1),u/(d-1)
        if tu>=HALF:
            return None
        rem=W-loss_min
        sharpen=getattr(self,'tight_mark',False)
        if sharpen:
            # The removed label pays for itself and for the displacement
            # of the mean of the remaining labels.
            rem-=loss_min*(1-2*z)/(d-1-2*L+2*z)
        if rem<0:
            return 'capacity'
        dev=hi(rem*(1-2*tl)**2/k)
        if largest:
            take=k*max(ZERO,tl-low_hi)**2/((1-2*tl)**2*(1-2*low_hi))
        else:
            take=k*max(ZERO,xmin-tu)**2/((1-2*tu)**2*(1-2*xmin))
        if take>rem:
            return 'capacity'
        dev2=hi((rem-take)*(1-2*tl)**2/k)
        if largest:
            y2=max(low,tl-dev-sqrt(dev*dev+dev*(1-2*tl)))
            x2=min(x,tu-dev2+sqrt(dev2*dev2+dev2*(1-2*tl)))
        else:
            y2=max(y,tl-dev2-sqrt(dev2*dev2+dev2*(1-2*tl)))
            x2=min(x,tu-dev+sqrt(dev*dev+dev*(1-2*tl)))
        if y2>x2 or x2<tl:
            return 'capacity'
        dev=hi(dev*(1-2*y2))
        g0=self.g(tu)-rem/l
        g1=self.g(tl)
        if sharpen:
            v0,v1=scale_interval(y,z,self.g(z),self.g(y))
            r0,r1=divide(hl-v1,hu-v0,l,u)
            g0=max(g0,r0)
            g1=min(g1,r1)
            if g0>g1:return 'capacity'
        B=1-beta-2*g1
        if B<=0:
            return None
        Xi=hi((self.eta-self.g(x2))*rem)
        if sharpen and largest:
            Xi=hi(Xi-take*max(ZERO,self.g(low_hi)-self.g(x2)))
            if Xi<0:return 'capacity'
        C=hi(Xi/(l*l*k*(1-2*x2/l)**2))
        parts=max(5,len(shape.parts))
        body=getattr(self,'shape_type',Shape)(
            l,u,x2,y2,self.g,g0,g1,B,1-beta-2*g0,C,Xi,d-1,dev,parts)
        body.separate=getattr(self,'separate',False)
        hints=Hint(body)
        # q is the probability of the distinguished label. Its two
        # conditional means are expressed relative to the original P.
        e0,e1=self.g(z),self.g(y)
        if not e0<=e1<1 or (not largest and e0<0):
            return None
        q0,q1=y*(1-e1),z*(1-e0)
        if q1>=1:
            return None
        v0,v1=scale_interval(y,z,e0,e1)
        hr0,hr1=hl-v1,hu-v0
        if hr0<0:
            return None
        r0=(beta*l+min(e0*hr0,e0*hr1))/(1-e0)
        r1=(beta*u+max(e1*hr0,e1*hr1))/(1-e1)
        delta0,delta1=1-q1-r1,1-q0-r0
        s0,s1=pl+delta0,ph+delta1
        p10,p11=s0-1,s1-1
        p00,p01=scale_interval(delta0,delta1,q0/(1-q0),q1/(1-q1))
        p00,p01=pl-p01,ph-p00
        if min(p10,p00)<=4 or p11>n-1:
            return None
        if largest:
            a,b1=scale_interval(L-1,U-1,e0+beta,e1+beta)
            m10,m11=divide(a-dh,b1-dl,1-e1,1-e0)
        else:
            m10=((L-1)*(e0+beta)-dh)/(1-e0)
            m11=((U-1)*(e1+beta)-dl)/(1-e1)
            if not 0<=m10<=m11:
                return None
        one=(int(floor(p10)),int(ceil(p11)))
        # A fixed tilt realizes both neighboring k values when selected.
        am0,am1=divide(m10,m11,p10,p11)
        if not (body.check(*one,am0) and body.check(*one,am1)):
            return None
        R=maxabs(delta0,delta1)
        v00=(vl-q1*(F(1,4)+R*R/(1-q1)))/(1-q0)
        v01=vh/(1-q1)
        if sharpen:
            phi=lambda a:(a-floor(a))*(1-a+floor(a))
            phi0=min(phi(p10),phi(p11)) if floor(p10)==floor(p11) else ZERO
            phi1=(max(phi(p10),phi(p11)) if floor(p10+HALF)==floor(p11+HALF)
                  else F(1,4))
            r=minabs(delta0,delta1)
            v00=(vl-q1*(phi1+R*R/(1-q1)))/(1-q0)
            v01=(vh-q0*(phi0+r*r/(1-q0)))/(1-q1)
            if v01<0 or v00>v01:return None
        if v00<=0 or (not largest and v01>1):
            return None
        a0=p10-1
        a1=p11-1+F(1,4)/p10
        if sharpen:
            a0=p10-1+phi(p10)/p10
            a1=p11-1+phi(p11)/p11
        c0=p00-1+v00/p01
        c1=p01-1+v01/p00
        qm0,qm1=scale_interval(q0,q1,m10,m11)
        ma0,ma1=scale_interval(qm0,qm1,a0,a1)
        mu0,mu1=divide(-ma1,-ma0,(1-q1)*p00*c0,(1-q0)*p01*c1)
        corr0,corr1=scale_interval(qm0,qm1,1-a1/c0,1-a0/c1)
        de0,de1=scale_interval(y,z,e0+beta,e1+beta)
        d0=dl-de1+corr0
        d1=dh-de0+corr1
        if d0<=0:
            return None
        d0/=1-q0
        d1/=1-q1
        if verbose:
            print('conditional',*(float(t) for t in
                (y,z,y2,x2,p00,p01,v00,v01,d0,d1,mu0,mu1)))
        shifts=(mu0,mu1)
        joint=None
        if getattr(self,'joined',False):
            joint=(((q0,q1,s0,s1),),corr0-de1,corr1-de0)
        if (hasattr(self,'pivot') and
            self.pivot(body,hints,L,U,w,W,p00,p01,v00,v01,d0,d1,shifts,joint)):
            return 'marked'
        if largest:
            return None
        choices=self.records(L,U,w,W,p00,p01,v00,v01,d0,d1,(q0,q1,s0,s1))
        for p,v,dd,m,weights,ranges,slack in choices:
            fp,fv,fd=float(p),float(v),float(dd)
            fw=tuple(map(float,weights))
            offset=float((mu0+mu1)/2)
            for i in trial_grid(hints,fp,fv,fd,m,fw,ranges,offset=offset):
                ls,c,q=slopes(fp,fv,fd,m,fw,i/10)
                rows=rotated(ls,c,q,False)
                if not rows or not all(raw_kernel(hints,*bounds,l0+offset,a+b0*offset,b0,exact=False)
                                       for bounds,(l0,a,b0) in zip(ranges,rows)):
                    continue
                ls,c,q=slopes(p,v,dd,m,weights,F(i,10))
                rows=rotated(ls,c,q)
                if not rows:
                    continue
                for mu in shifts:
                    extra=3*body.x+abs(mu)
                    if q*(1-body.x)<2*abs(c)*((1+abs(mu))*body.x+extra)+extra**2:
                        break
                    for bounds,(l0,aa,bb) in zip(ranges,rows):
                        a=(aa[0]+min(mu*bb[0],mu*bb[1]),
                           aa[1]+max(mu*bb[0],mu*bb[1]))
                        if not raw_kernel(body,*bounds,l0+mu,a,bb,debug=verbose):
                            break
                    else:
                        continue
                    break
                else:
                    return 'condition'
        return None


class Split(Conditional):
    split_max=True


def divide(a,b,c,d):
    assert c*d>0
    v=(a/c,a/d,b/c,b/d)
    return min(v),max(v)


def weighted_sum(coeff,box):
    return (sum(min(h*a,h*b) for h,(a,b) in zip(coeff,box)),
            sum(max(h*a,h*b) for h,(a,b) in zip(coeff,box)))


def skew_float(L,theta,omega,weights,g,sa,sb):
    r=g*min(weights[0]*L[0]**2,weights[2]*L[2]**2)
    if not r:return None
    z=[s*fsqrt(max(0,t*t-r*u/w)) for s,u,t,w in
       zip((sa,sb,1),(1,-2,1),L,weights)]
    a=sum(h*v for h,v in zip(omega,z))
    b=sum(h*v for h,v in zip(theta,z))-a
    if abs(b)<.05:return None
    return [(t,v,(t-a*v)/b,(v-a*t)/b) for t,v in zip(L,z)]


def skew_exact(L,theta,omega,weights,g,sa,sb):
    r=g*min(weights[0]*L[0]**2,weights[2]*L[2]**2)
    if r<=0:return None
    nu=[r*u/w for u,w in zip((1,-2,1),weights)]
    z=[]
    for s,n,t in zip((sa,sb,1),nu,L):
        if t*t<n:return None
        a,b=root(t*t-n),sqrt(t*t-n)
        z.append((a,b) if s>0 else (-b,-a))
    a0,a1=weighted_sum(omega,z)
    b0,b1=weighted_sum([h-r for h,r in zip(theta,omega)],z)
    if b0*b1<=0:return None
    args=[]
    for t,(u,v) in zip(L,z):
        al,au=scale_interval(u,v,a0,a1)
        loB,hiB=divide(t-au,t-al,b0,b1)
        loR,hiR=divide(u-max(a0*t,a1*t),v-min(a0*t,a1*t),b0,b1)
        args.append((t,(u,v),(lo(loB),hi(hiB)),(lo(loR),hi(hiR))))
    chi=(args[0][3][0]-1)/nu[0]
    return args,nu,chi,a0,a1,b0,b1


class Skew(Split):
    combined=True

    def skew(self,s,hints,p,v,d,m,weights,ranges,slack,
             L,U,pl,ph,vl,vh,dl,dh,context,verbose):
        if slack<=0:
            return False
        _,theta,omega=reference(p,v,d,m)
        ft=tuple(map(float,theta))
        fo=tuple(map(float,omega))
        fp,fv,fd=float(p),float(v),float(d)
        fw=tuple(map(float,weights))
        x,y,*_=context
        if m<6:return False
        probes=trial_grid(hints,fp,fv,fd,m,fw,ranges,ft,fo)
        if not probes:return False
        by_slope={}
        for k,c,sa,sb in probes:
            by_slope.setdefault(k,[]).append((c,sa,sb))
        for k,signs in by_slope.items():
            ls,_,_=slopes(fp,fv,fd,m,fw,k/10)
            for c,sa,sb in signs:
                data=skew_float(ls,ft,fo,fw,c/100,sa,sb)
                if not data or not all(
                    raw_kernel(hints,*bounds,t,a,b,first=r,exact=False)
                    for bounds,(t,a,b,r) in zip(ranges,data)):
                    continue
                exactL,_,_=slopes(p,v,d,m,weights,F(k,10))
                ans=skew_exact(exactL,theta,omega,weights,F(c,100),sa,sb)
                if not ans:continue
                args,nu,chi,a0,a1,b0,b1=ans
                # Sum of all extra terms in the ordered-pair moment.
                Bmin=minabs(b0,b1)
                M=s.x
                Ag=x*(U*s.energy/(1-2*M)**2+U*s.C**2)
                mul=(M-1+8*M*maxabs(a0,a1)/Bmin+
                     max(ZERO,maxabs(a0,a1)**2-1)*M/Bmin**2+
                     max(ZERO,1-minabs(a0,a1)**2)*9*M*M/Bmin**2)
                edge=(2*max(ZERO,-chi)*(1-2*y)**2*U*s.energy/self.k+
                      max(ZERO,mul)*Ag/s.B)
                # Subtract the tangent of 1/k at m. Its residual is
                # nonnegative, so the negative center may be dropped.
                extra=ZERO
                for j in (0,2):
                    Wj=ph*theta[j]-min(dl*omega[j],dh*omega[j])
                    lim=max(F((r-m)**2,r*m*m) for r in ranges[j])
                    extra+=nu[j]*Wj*lim
                if extra*edge>slack*(pl*(pl-1)+vl):continue
                if all(raw_kernel(s,*bounds,t,a,b,first=r,debug=verbose)
                       for bounds,(t,a,b,r) in zip(ranges,args)):
                    return True
        return False


def times1(a,b):
    return (a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[1]*b[1])


def times2(a,b):
    return (a[0]*b[0],a[0]*b[1]+a[1]*b[0],
            a[0]*b[2]+a[1]*b[1]+a[2]*b[0],a[1]*b[2]+a[2]*b[1],a[2]*b[2])


def square(a):
    return (a[0]**2,2*a[0]*a[1],2*a[0]*a[2]+a[1]**2,2*a[1]*a[2],a[2]**2)


class WaterPoly:
    limited_high=True

    def water(self,L,U,loss0,loss1,Hmax,x,y,correction=ZERO):
        if super().water(L,U,loss0,loss1,Hmax,x,y,correction):
            return True
        e=self.g(y)
        if e<=0:
            return False
        n,d,b=self.n,self.d,self.b
        P=self.waterP
        A=tuple(self.eta-(1-b/n)*t/d for t in (L,U))
        B=tuple(1-2*t/d for t in (L,U))
        R=n-L,n-U
        H=times1((L,U),A)
        D=times1(B,R)
        AR=times1(A,R)
        B2=times1(B,(ONE,ONE))
        upper=max((a-loss0*t)/q for a,t,q in zip(H,B2,D))
        if upper<=0:
            return False
        c=F(5)
        if n*b+P>=c:
            v=max(ZERO,(4*b*b/(e+upper)**2-self.waterA)/(n*b+P))
            c=P+(c-P)/(1+F(3,2)*v)
        den=square(D)
        d3=times2(D,B2)
        scale=1+P/(n*b)
        cap=self.eta-self.g(x)
        for loss in (loss0,loss1):
            S=tuple(a-loss*t for a,t in zip(H,B2))
            E=times2(tuple(a-2*loss*t for a,t in zip(H,B2)),AR)
            pos=square(tuple(e*t+v for t,v in zip(D,S)))
            neg=square(tuple(e*t-v for t,v in zip(D,S)))
            factor=4*b*(b-scale*(cap*loss-correction))
            if any(factor*z<4*b*scale*(n*h+loss*loss*f)+self.waterA*i+c*j
                   for z,h,f,i,j in zip(den,E,d3,pos,neg)):
                return False
        return True


class Tight(WaterPoly,Rotate):
    pass


class High(WaterPoly,Skew):
    pass


class Fine(Tight):
    def refine(self,L,U,w,W,div=4,steps=3,verbose=False):
        if steps>=6:
            div=max(div,16)
            steps=max(steps,9)
        return super().refine(L,U,w,W,div=div,steps=steps,verbose=verbose)


class Single(Tight):
    separate=True
    combined=True


class SingleFine(Fine):
    separate=True
    combined=True


class SingleHigh(High):
    separate=True


class Pivot(Single):
    # Four endpoint tilts at the integer sizes m-r,m,m,m+s.
    # All linear expressions are in the basis P,q=J-(m-1)P,D.
    def pivot(self,shape,hints,L,U,w,W,pl,ph,vl,vh,dl,dh,shifts=None,joint=None):
        p=(pl+ph)/2
        m0=round(p)
        cache={}
        actual=shifts and getattr(self,'actual',False)
        def amp(k,sign):
            key=k,sign
            if key not in cache:
                cache[key]=hints.proposal(k,k,sign)
                if shifts and not actual:
                    cache[key]=max(ZERO,cache[key]+(shifts[0] if sign<0 else -shifts[1]))
            return cache[key]
        for m in (m0,m0+(-1 if p<m0 else 1)):
            if m<=5 or m>=self.n:continue
            q=p*(p-m)+(vl+vh)/2
            R=(m-1)*(dl+dh)/2
            b,v=amp(m,-1),amp(m,1)
            if b+v<=0:continue
            def test(h,j,t,constant=ZERO):
                if shifts:
                    # For a conditional law q=P(P-m)+V. Keep the
                    # quadratic dependence on the mean before bounding.
                    lin=h-j*m
                    if j>0:x=min(ph,max(pl,-lin/(2*j)))
                    else:x=pl if j*(pl+ph)+lin>=0 else ph
                    if (constant+x*(j*x+lin)+min(j*vl,j*vh)
                        +min(t*dl,t*dh))>=0:
                        return True
                    if not joint:return False
                    # Test the same affine inequality after multiplying
                    # by the probability of no marks and returning to
                    # the unconditional moments.
                    selected,eta0,eta1=joint
                    def value(s):
                        i=floor(s)
                        return constant+(h-j*(m-1))*s+j*i*(2*s-i-1)
                    c=constant+min(t*eta0,t*eta1)
                    for q0,q1,s0,s1 in selected:
                        top=max([value(s0),value(s1)]+
                                [value(i) for i in range(ceil(s0),floor(s1)+1)])
                        c-=max(q0*top,q1*top)
                    return self.gap(L,U,w,W,j,((m-1)*j-h)/2,t/2,c)>=0
                return self.gap(L,U,w,W,j,((m-1)*j-h)/2,t/2,constant)>=0
            for r,s in ((1,1),(1,2),(2,1),(2,2)):
                i,j=m-r,m+s
                if i<=4 or j>self.n:continue
                a,u=amp(i,-1),amp(j,1)
                if not a or not u:continue
                # Midpoint rejection is a hint, never a proof step.
                offset=sum(shifts)/2 if actual else ZERO
                left=(R+(offset-u)*q)/(r*(a+u))
                right=(R+(offset+a)*q)/(s*(a+u))
                mid=p-left-right
                tilt=offset*p-(dl+dh)/2+a*left-u*right
                if (min(left,right,mid)<0 or tilt<-b*mid or tilt>v*mid
                    or left/i+mid/m+right/j>1):
                    continue
                # Coefficients of q,D in left and right.
                def weights_ok(mu):
                    lq,lt=(mu-u)/(r*(a+u)),(m-1)/(r*(a+u))
                    rq,rt=(mu+a)/(s*(a+u)),(m-1)/(s*(a+u))
                    if not test(-ONE/m,-r*lq/(m*i)+s*rq/(m*j),
                                -r*lt/(m*i)+s*rt/(m*j),ONE):
                        return False
                    if not (test(ZERO,lq,lt) and test(ZERO,rq,rt)):
                        return False
                    zq,zt=-lq-rq,-lt-rt
                    yq,yt=a*lq-u*rq,a*lt-u*rt-1
                    return (test(b+mu,b*zq+yq,b*zt+yt)
                            and test(v-mu,v*zq-yq,v*zt-yt))
                if not all(weights_ok(mu) for mu in (shifts if actual else (ZERO,))):
                    continue
                if all(shape.check(k,k,t+mu) for k,t in
                       ((i,-a),(m,-b),(m,v),(j,u))
                       for mu in ((ZERO,) if actual else shifts or (ZERO,))):
                    return True
        return False


class PivotFine(Fine,Pivot):
    pass


class Corners(Single):
    # Normalize the three moment equations by P. Interpolation over
    # (J/P,D/P) permits a fixed support of three consecutive sizes.
    reserve=ZERO

    def corners(self,shape,hints,L,U,w,W,pl,ph,vl,vh,dl,dh,context):
        m=round((pl+ph)/2)
        if m<=5 or m>=self.n:
            return False
        ql,qh=pl-1+vl/ph,ph-1+vh/pl
        hl,hh=dl/ph,dh/pl
        lower=max(vl+max(pl-m,m-ph,ZERO)**2,
                  self.gap(L,U,w,W,ONE,F(2*m-1,2),ZERO,F(m*m)))
        weight=lo((lower-self.reserve)/ph)
        if weight<=0:
            return False
        qs=lo(ql),hi(qh)
        hs=lo(hl),hi(hh)
        for q,h in product(qs,hs):
            p=m*m/(2*m-1+weight-q)
            d=h*p
            v=p*(q+1-p)
            ref=reference(p,v,d,m)
            if not ref:
                return False
            weights=ref[0]
            fp,fv,fd=float(p),float(v),float(d)
            fw=tuple(map(float,weights))
            ints=((m-1,m-1),(m,m),(m+1,m+1))
            for i in trial_grid(hints,fp,fv,fd,m,fw,ints):
                ls,c,q0=slopes(fp,fv,fd,m,fw,i/10)
                data=rotated(ls,c,q0,False)
                if not data or hints.x*(1+8*abs(c)/q0+9*hints.x/q0)>1:
                    continue
                if not all(raw_kernel(hints,k,k,*arg,exact=False)
                           for k,arg in zip((m-1,m+1,m),
                                            (data[0],data[2],data[1]))):
                    continue
                ls,c,q0=slopes(p,v,d,m,weights,F(i,10))
                data=rotated(ls,c,q0)
                if not data or shape.x*(1+8*abs(c)/q0+9*shape.x/q0)>1:
                    continue
                if all(raw_kernel(shape,k,k,*arg)
                       for k,arg in zip((m-1,m,m+1),data)):
                    break
            else:
                if not self.reserve:
                    return False
                # The mass reserve is reserve/m^2. Pay for an excess
                # separately at each corner, including its P/p factor.
                jm=pl*(pl-1)+vl
                slack=self.reserve*p*jm/(m*m*ph*(p*(p-1)+v))
                if not Skew.skew(self,shape,hints,p,v,d,m,weights,ints,
                                 slack,L,U,p,p,v,v,d,d,context,False):
                    return False
        return True


class CornerPivot(Pivot,Corners):
    pass


class Dispersion:
    # Cauchy over the other d-1 labels improves the range of each
    # individual target. Use independent bounds before fixing the minimum.
    def extreme(self,L,U,dev,x,y):
        d=self.d
        tl,tu=L/d,U/d
        def local(z):
            den=d-1-2*L+2*z
            if den<=0:return dev
            return hi(dev*den/(den+1-2*z))
        a=local(tu)
        y=max(y,tl-a-sqrt(a*a+a*(1-2*tl)))
        a=local(x)
        x=min(x,tu-a+sqrt(a*a+a*(1-2*tl)))
        return x,y

    def spread_cut(self,L,U,w,W,x,y,yu,corr):
        # Subtract the common weighted mean before bounding the energy.
        d=self.d
        tl,tu=L/d,U/d
        overall=d*x-L
        lower=(1-2*x)*w*w/overall if overall>0 else ZERO
        rem=overall-x+yu
        if yu<tl and rem>0:
            left=(1-2*x)*(1-2*tu)*w/self.k-(x-y)*(tu-y)/(1-2*y)
            right=(1-2*x)*(1-2*tl)*W/self.k-(x-yu)*(tl-yu)/(1-2*yu)
            dist=max(ZERO,left,-right)
            corr+=self.k**2*dist**2/((1-2*tl)**2*(1-2*x)*rem)
        return max(corr,lower)


class Sharp(Dispersion,PivotFine):
    pass


class Oblique(Dispersion,Corners):
    reserve=F(1,400)


class Marked(Dispersion,PivotFine,Split):
    minimum_limit=F(1,4)

    def trial(self,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,verbose,context,xmin,x):
        if context[2]-context[1]>F(1,200) or ph-pl>F(1,40):
            return None
        return super().trial(shape,L,U,w,W,pl,ph,vl,vh,dl,dh,
                             verbose,context,xmin,x)


class Maximum(Marked):
    clipping=False

    def extension(self,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,qbounds,
                  wide,verbose,context):
        mode=super().extension(shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,
                               qbounds,wide,verbose,context)
        x,y,z,*_=context
        if (mode or wide or self.clipping or z-y>F(1,500)
            or ph-pl>F(1,40) or x<=L/self.d):
            return mode
        args=shape,L,U,w,W,pl,ph,vl,vh,dl,dh,verbose,context
        self.clipping=True
        try:
            for i in (9,8,6):
                a=L/self.d+(x-L/self.d)*i/10
                if self.evaluate(L,U,w,W,div=len(shape.parts),ybox=(y,z),xcap=a):
                    break
            else:
                return None
        finally:
            self.clipping=False
        stack=[(a,x,5)]
        while stack:
            a,b,r=stack.pop()
            if Conditional.trial(self,*args,a,b,largest=True):
                continue
            if not r:
                return None
            mid=(a+b)/2
            stack.extend(((a,mid,r-1),(mid,b,r-1)))
        return 'maximum'


class Residual(Maximum):
    actual=True


class Unified(Residual,Oblique):
    def refine(self,L,U,w,W,div=4,steps=3,verbose=False):
        if steps>=6:
            div=max(div,12)
            steps=max(steps,8)
        return Four.refine(self,L,U,w,W,div=div,steps=steps,verbose=verbose)


class Deficit:
    # Bound the deficits of all low targets jointly, then use the
    # integer-distance version of the anchor exchange inequality.
    def repeat_cap(self,L,U,x,y,w,W,remove=None):
        d,n,b,k=self.d,self.n,self.b,self.k
        a,c=n-U,n-L
        if a<2 or x<=L/d or d-2*U<=(n-1)*(1-2*y):
            return x
        loss=W/k
        total=(d-2*U)*loss/(d-2*U-(n-1)*(1-2*y))
        if hasattr(self,'deficit_mean'):
            # In the rest of this function y appears only through the
            # upper bound (x-y)*total on sum (x-x_i)u_i.
            y,total=self.deficit_mean(L,U,W,y,total)
        lost=ZERO if remove is None else 1-2*remove
        pay=ZERO if remove is None else 2*remove
        if remove is not None and (remove>=L/d or d-2*U-lost<=n-1):return x
        q=1/b
        r=k/b
        def f(v):
            return min((v*(2*t-pay)-(n-1)*v*v-(1-2*v)*(t*t/(d-2*t)+loss)
                        -2*(v-y)*total)/(d-2*t-lost-(n-1)*(1-2*v))
                       for t in (L,U))
        def excludes(z,u,e):
            l,h=a+z,min(F(n),c+u)
            if l>h or l<4*b*a*z:
                return True
            base=2*b*z-k*z*z-self.eta-2*b*z/l+2*(1-u)*k*e
            if base>0 and base**2>b*(1/l-F(1,n))*(1-4*b*a*z/l):
                return True
            if c-a>F(1,3):
                return False
            if (hasattr(self,'pair_integer')
                and self.pair_integer(L,U,w,W,total,z,u,e,y,lost,pay)):
                return True
            mid=min(h,max(l,F(n,2)))
            mass=mid*(1-mid/n)
            low=(q-F(1,n))*z+1-q
            cross=min(l*low,h*low)
            v=r*(z+2*e)
            center=l*(low+(1-z)*v)/(q*(1-2*z)**2+4*(1-z)*z*v)
            if center<=0:return False
            S=(a+c+z+u)/2
            val=S+center*(1-z-u)
            for t in ((floor(val)+HALF-S)/(1-z-u),F(round(2*center),2),center):
                if not 0<t<l/(2*u):continue
                low_s=a+t+min((1-2*t)*z,(1-2*t)*u)
                high_s=c+t+max((1-2*t)*z,(1-2*t)*u)
                sq=(min(low_s-floor(low_s),1+floor(high_s)-high_s)**2
                    if floor(low_s)==floor(high_s) else ZERO)
                left=2*t*(1-u)*(l-2*t*u)
                if (2*t).denominator!=1:left-=u*sq/2
                if left>=0 and left*v>mass-2*t*cross+q*t*t*(1-2*z)**2-sq:
                    return True
            return False
        upper=x
        bottom=L/d
        upper_f=f(upper)
        for _ in range(getattr(self,'cap_steps',10)):
            z=(bottom+upper)/2
            fz=f(z)
            if excludes(z,upper,max(ZERO,min(fz,upper_f))):
                upper,upper_f=z,fz
            else:
                bottom=z
        return hi(upper)


class Refined(Deficit,Unified):
    pass


def lattice_gain(n,T,x,q,Z,e,j,t,s=0):
    # Upper bound for E[(K_0+K_i-j-t H)(K_0+K_i-j-1-t H)] / B.
    # Z=sum f_i, e=f_i in Section 32; these are scaled by kappa_B.
    l=2*j+1
    m=n-j
    r=2-F(1,n)-q
    y=T+(t-1)*x
    c=2*m-1+t-2*y
    g=2*n-2*T-(t+l-2)*x
    core=((y+s*x)**2+F(t*(l-t),2)*x*x-(c-2*s*x)*Z
          -(t*g+(s-1)*c-2*s*(s+t-1)*x)*e)
    return (q*(m*(m-1)+t*n)-t*n-2*(m-1)*T
            +(s*(s+1-2*m)-2*((n-1)*t-(m-1)))*x+r*core)


class Lattice(Refined):
    def pair_integer(self,L,U,w,W,total,z,u,e,y,lost=ZERO,pay=ZERO):
        b,d,k,n=self.b,self.d,self.k,self.n
        if not 0<z<=u<HALF:return False
        low=max(ZERO,L*L/(d-2*L)+w/k-total)
        high=U*U/(d-2*U)+W/k
        eu=u*u/(1-2*u)
        if low>high or e>eu:return True
        # A floating point guess makes no decision on a candidate box.
        X,S=float(z),float(n-U+z)
        B,K,E=float(b),float(k),float(e)
        ew=(1-B)*(n-S)-K*(float(low)-E)
        vv=K*X*(X+2*E)
        if vv<=0:return False
        opt=(2*S*((B-B/n)*X+K*E-(1-B)/2)-(1-2*X)*ew)/vv
        for s in getattr(self,'skips',(0,)):
            js=floor(S+ew-s*(B*X+K*E))
            for j in (js,js-1,js+1):
                if j<1 or j>n:continue
                t=min(2*j+1,max(1,round(opt-j-.5-s*(2-K*E/vv))))
                if self.lattice_test(L,U,z,u,low,high,e,eu,j,t,s):
                    return True
                if (getattr(self,'use_anchor',False) and u-z<F(1,300)
                    and self.anchor_pay(L,U,W,total,z,u,e,y,low,high,j,t,s,
                                        lost,pay)):
                    return True
        return False

    def lattice_test(self,L,U,z,u,low,high,e,eu,j,t,s):
        n,b=self.n,self.b
        for T,x in product((L,U),(z,u)):
            c=2*(n-j)-1+t-2*(T+(t-1)*x)
            tg=t*(2*n-2*T-(t+2*j-1)*x)
            Z=low if c-2*s*x>=0 else high
            f=e if tg+(s-1)*c-2*s*(s+t-1)*x>=0 else eu
            if (lattice_gain(n,T,x,1/b,Z,f,j,t,s)>=0 or
                lattice_gain(n,T,x,ONE,Z,f,j,t,s)>=0):
                return False
        return True


class Graded(Shape):
    # Geometric detail near the extremes, where the inverse coordinates
    # can be tight. Each breakpoint is rational and the segments meet.
    def __init__(self,L,U,x,y,g,G0,G1,B,Bhi,C,Xi,d,dev,div):
        super().__init__(L,U,x,y,g,G0,G1,B,Bhi,C,Xi,d,dev,1)
        nodes=[y+(x-y)*F(i*i,i*i+(div-i)**2) for i in range(div+1)]
        self.parts=[(lo(a/U),hi(c/L),lo(G0-g(a)),hi(G1-g(c)))
                    for a,c in zip(nodes,nodes[1:])]


class Joined(Lattice):
    shape_type=Graded
    joined=True


class Signed(Joined):
    skips=(0,1,-1)


class Focus(Joined):
    tight_mark=True
    skips=(0,-1)


def anchor_credit(j,t,s):
    a=j+t+2*s-2
    g=t+s-1
    if a<=0 or g<=0:return 0,ZERO
    return a,max(ONE,F(a,g*g),F(3,2*g))


class Debit(Focus):
    use_anchor=True
    def anchor_pay(self,L,U,W,total,z,u,e,y,low,high,j,t,s,lost=ZERO,pay=ZERO):
        d,n,b=self.d,self.n,self.b
        a,lam=anchor_credit(j,t,s)
        if not 0<a<n:return False
        left=n-1-a
        f=ONE
        scale=F(d-2*U-lost-left*(1-2*z))/lam
        if scale<=0:return False
        tests=[]
        for T,x in product((L,U),(z,u)):
            c=2*(n-j)-1+t-2*(T+(t-1)*x)
            tg=t*(2*n-2*T-(t+2*j-1)*x)
            g=tg+(s-1)*c-2*s*(s+t-1)*x
            if g<=0:return False
            scale=min(scale,g)
            num=(x*(2*T-pay)-left*x*x-(1-2*x)*(T*T/(d-2*T)+W/self.k)
                 -2*(x-y)*total)
            den=d-2*T-lost-left*(1-2*x)
            f=min(f,num/den)
            Z=low if c-2*s*x>=0 else high
            tests.append((T,x,Z))
        if f<=e:return False
        for T,x,Z in tests:
            for q in (1/b,ONE):
                r=2-F(1,n)-q
                if lattice_gain(n,T,x,q,Z,e,j,t,s)>=r*scale*(f-e):
                    return False
        return True


class Staged(Debit):
    # The tbox upper endpoint and a rounded-down lower bound on the
    # minimum are shared across many descendants of a fixed main node.
    def __init__(self,*args):
        super().__init__(*args)
        self.shared=lru_cache(5000)(self.coarse_cap)

    def cap(self,L,U,top,dev,loss):
        return top

    def coarse_cap(self,L,U,w,W,y):
        top=self.tbox(L,U)[2]
        return super().repeat_cap(L,U,top,y,w,W)

    def repeat_cap(self,L,U,x,y,w,W):
        return min(x,self.shared(L,U,w,W,F(floor(16*y),16)))

    def refine(self,L,U,w,W,div=4,steps=3,verbose=False):
        if steps>=6:
            div=max(div,12)
            steps=max(steps,8)
        elif U-L<=F(1,20):
            div=max(div,6)
            steps=max(steps,5)
        return Four.refine(self,L,U,w,W,div=div,steps=steps,verbose=verbose)


class TraceShape(Graded):
    trace_bound=True


class Trace(Staged):
    shape_type=TraceShape


def shear(bins,k,ml,mu,bl,bh,T,ez,mass,exact,extended=False):
    # Change the two covariance directions before taking the inverse.
    # For nonnegative tilt the two directions have nonnegative covariance.
    zero,one=(ZERO,ONE) if exact else (0.,1.)
    if bh<ml or bl>mu:return False
    bl=max(ml,bl)
    bh=min(mu,bh)
    r=min(bh,max(bl,(ml+mu)/2))
    ey=(mu-r)*(r-ml)/((1-ml)*(1-mu))
    q0,q1=(1-bh)/(k-bh),(1-bl)/(k-bl)
    ma=(1-one/k)*(1-bl/k)
    mb=(1-one/k)*(1-bl)
    power=T*(quartic_root(T) if exact else T**.25)
    rows=(MORE_ROWS if exact else MORE_FLOAT) if extended else (ROWS if exact else FLOAT_ROWS)
    data=[(m,M,a/(1+a),b/(1+b)) for m,M,a,b in bins]
    for i in (4,2,6,1,8):
        t=one*i/16
        den=1-t*t*q1
        e=(ez+t*t*q1*ey)/den
        if e>=1:continue
        zl,zu=zero,zero
        yl,yu=one/(1-bl),one/(1-bh)
        for m,M,a,b in data:
            x,y=a-t*q1,b-t*q0
            zl=min(zl,x/(1-(M if x<0 else m)*(1+a))+t/(k-bl))
            zu=max(zu,y/(1-(M if y>0 else m)*(1+b))+t/(k-bh))
            yl=min(yl,(1-t*a)/(1-m*(1+a)),(1-t*b)/(1-m*(1+b)))
            yu=max(yu,(1-t*a)/(1-M*(1+a)),(1-t*b)/(1-M*(1+b)))
        osc=yu-yl
        ym=max(yu-1/(1-bl),1/(1-bh)-yl)
        ca=ma/(den*(1-e))
        cb=mb/den
        for a,b,p,c,K in rows:
            if cb*osc**2*max(mass,one*K/k)>c*(1-4/T):continue
            f=a+b/power
            mid=min(f*zu/(5+f),max(f*zl/(5+f),(zu+zl)/2))
            radius=ca*max(zu-mid,mid-zl)**2+cb*ym*ym/k
            if f*radius+5*ca*mid**2+p*e/((1-e)*T)<=1:return True
    return False


class MixedShape(TraceShape):
    shear=staticmethod(shear)
    def __init__(self,L,U,x,y,g,G0,G1,B,Bhi,C,Xi,d,dev,div):
        super().__init__(L,U,x,y,g,G0,G1,B,Bhi,C,Xi,d,dev,div)
        core=g.__self__
        self.mixed=(L*core.k>=2*(core.eta-G0+C))


class Mixed(Trace):
    shape_type=MixedShape


class Double(Mixed):
    def extension(self,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,qbounds,
                  wide,verbose,context):
        mode=super().extension(shape,L,U,w,W,pl,ph,vl,vh,dl,dh,admissible,
                               qbounds,wide,verbose,context)
        x,y,z,*_=context
        if (mode or wide or self.clipping or z-y>F(1,200)
            or ph-pl>F(1,40) or z>=L/self.d or x<=L/self.d):
            return mode
        from universal_geom_dual import pair
        return pair(self,Hint,shape,L,U,w,W,pl,ph,vl,vh,dl,dh,verbose,context)


class Wrapped(Double):
    covered=True


class Adjacent(Double):
    clip_dual=True

    def pivot(self,shape,hints,L,U,w,W,pl,ph,vl,vh,dl,dh,shifts=None,joint=None):
        if super().pivot(shape,hints,L,U,w,W,pl,ph,vl,vh,dl,dh,shifts,joint):
            return True
        if not shifts or not joint:return False
        from universal_geom_dual import adjacent,Band
        return adjacent(self,shape,hints,(L,U,w,W),Band(pl,ph),Band(vl,vh),
                        Band(dl,dh),Band(*shifts),joint)


class Jensen(Adjacent):
    cap_steps=13

    def deficit_mean(self,L,U,W,y,total):
        # u_i <= x_i^2/(1-2x_i). Apply Jensen with weights u_i to
        # ((t/x_i-1)_+)^2, where t=L/d. Combine with inequality (94).
        if total<=0 or L<=0:return y,total
        d,n=self.d,self.n
        D=d-2*U
        N=n-1
        C=D-N
        t=L/d
        if C<=0 or not y<t<HALF:return y,total
        M=(1-2*t)**2*W/self.k
        rhs=D*W/self.k
        left,right=ZERO,total
        for _ in range(15):
            v=(left+right)/2
            h=rhs-C*v
            g=2*N*t*v-h
            if h<0 or (g>0 and v*g*g>M*h*h):
                right=v
            else:
                left=v
        center=lo(t/(1+sqrt(M/right)))
        return max(center,y),right

    def refine(self,L,U,w,W,div=4,steps=3,verbose=False):
        if steps<6:return super().refine(L,U,w,W,div,steps,verbose)
        return (super().refine(L,U,w,W,div,steps)
                or Four.refine(self,L,U,w,W,div=max(16,div),steps=max(9,steps),
                               verbose=verbose))


class Trim(Jensen):
    def __init__(self,*args):
        super().__init__(*args)
        self.trimmed=lru_cache(8000)(self.trimmed_cap)

    def trimmed_cap(self,L,U,w,W,y,upper):
        # Omit one low label from the exchange sum, retaining all labels
        # in the upper bounds for the nonnegative dispersion and cost.
        top=self.tbox(L,U)[2]
        return Deficit.repeat_cap(self,L,U,top,y,w,W,remove=upper)

    def trim_cap(self,L,U,x,y,yu,w,W):
        if yu>F(1,8) or yu-y>F(1,50) or U-L>F(1,25):return x
        upper=F(ceil(32*yu),32)
        if upper>=L/self.d:return x
        return min(x,self.trimmed(L,U,w,W,F(floor(16*y),16),upper))


class ExtendedShape(MixedShape):
    extended=True
    rows=MORE_ROWS

    @staticmethod
    def shear(*args):
        return shear(*args,extended=True)


class Extended(Trim):
    shape_type=ExtendedShape


METHODS={'rotate':Rotate,'condition':Conditional,'split':Split,'skew':Skew,
         'tight':Tight,'high':High,'fine':Fine,'single':Single,
         'single-high':SingleHigh,'single-fine':SingleFine,
         'pivot':Pivot,'pivot-fine':PivotFine,'corners':Corners,
         'corner-pivot':CornerPivot,'sharp':Sharp,'oblique':Oblique,
         'marked':Marked,'maximum':Maximum,'residual':Residual,
         'unified':Unified,'refined':Refined,'lattice':Lattice,'joined':Joined,
         'signed':Signed,'focus':Focus,'debit':Debit,'staged':Staged,
         'trace':Trace,'mixed':Mixed,'double':Double,'wrapped':Wrapped,
         'adjacent':Adjacent,'jensen':Jensen,'trim':Trim,'extended':Extended}


def report(rows,output=None):
    assert rows
    total=Counter()
    kinds=('direct','layers','water','capacity','rotate','condition',
           'split-condition','skew','pivot','corner','marked','maximum','dual')
    for row in sorted(rows):
        s=rows[row].copy()
        assert s['nodes']==2*(s['refine']+sum(s[k] for k in kinds))-1
        assert sum(s['y-'+k] for k in kinds)>=s['refine']
        print('cell',*row,dict(s),file=output,flush=True)
        current=s.pop('depth')
        total.update(s)
        total['depth']=max(total['depth'],current)
    print('PASS',len(rows),'cells in',len(set(r[0] for r in rows)),
          'dimensions',dict(total),file=output,flush=True)


def verify(path):
    with open(path,encoding='ascii') as f:
        rows=reader(f)
        assert next(rows)==['d','n','h','method','depth']
        data=[(int(d),int(n),int(h),method,int(depth))
              for d,n,h,method,depth in rows]
    assert data and data==sorted(data)
    assert len(set(r[:2] for r in data))==len(data)
    results={}
    for d,n,h,method,depth in data:
        assert d>n>=12 and 0<depth<=40
        z=METHODS[method](d,n,h)
        assert z.certify(depth=depth,limit=1500000,verbose=True),(d,n,h,z.stats)
        results[d,n,h,method,depth]=z.stats
    report(results)


if __name__=='__main__':
    import sys
    from universal_geom_frontier import choose
    from time import monotonic
    if not __debug__:
        raise RuntimeError('Do not use -O')
    if sys.argv[1]=='check':
        verify(sys.argv[2])
        sys.exit(0)
    for entry in sys.argv[1:]:
        d,n=map(int,entry.split(','))
        h=choose(d,n)
        h=0 if h==n else h
        start=monotonic()
        z=Rotate(d,n,h)
        ok=z.certify(depth=24,limit=15000,verbose=True)
        print('cell',d,n,ok,z.stats,round(monotonic()-start,3),flush=True)
