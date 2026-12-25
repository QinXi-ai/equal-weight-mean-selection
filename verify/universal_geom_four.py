"""Four tilted integer layers plus a zero atom, with exact box bounds.

The layer certificate uses only comparisons of rational functions.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import ceil, floor

from anchor_rational import F, root, sqrt, lo, hi
from universal_geom_minimum import guard


ZERO,ONE=F(0),F(1)
HALF=F(1,2)
ROWS=((F(5,3),8,2,F(1,3),10),(F(9,5),7,2,F(9,20),10),
      (F(3,2),F(43,5),F(9,5),F(1,5),12))


def num(x):
    return F(int(x.numerator),int(x.denominator))


@lru_cache(16000)
def quartic_root(x):
    return root(root(x))


class Four:
    def __init__(self,d,n,h=0):
        self.d=d
        self.n=n
        self.geometry=z=guard(d,n,h)
        assert z is not None
        self.b=b=num(z.bb)
        self.eta=e=1-b
        self.k=k=2*b-1-b/n
        self.theta=num(z.theta)
        self.s0=s=num(z.coarse)
        self.cut=lo((e+s)/(1-b/n+2*s))
        self.top=self.cut
        self.c0=1/(2*num(z.lam))
        self.stats=Counter()
        self.fail=None
        T=n*b
        self.waterA=F(4,3)+F(19,2)/(T*quartic_root(T))
        self.waterP=F(5,4)
        self.tbox=lru_cache(10000)(self._tbox)

    def g(self,x):
        return self.eta-self.k*x/(1-2*x)

    def exclude(self,A,z,u,tL=ZERO,tU=ZERO,dev=None,extra=ZERO):
        b,n,d,k=self.b,self.n,self.d,self.k
        if A+z>n or 4*b*A*z>A+z:
            return True
        e=ZERO
        if dev is not None:
            den=d-n+1-2*d*tL+2*(n-1)*u
            val=min((d*(2*x*tL-tL*tL)-(n-1)*x*x for x in (z,u)))
            if den>0:
                e=k*max(0,val-dev+2*extra)/den
        lhs=2*b*z-k*z*z-self.eta-2*b*z/(A+z)+2*(1-u)*e
        return lhs>0 and lhs*lhs>b*(1/(A+z)-F(1,n))*(1-4*b*A*z/(A+z))

    def _tbox(self,L,U):
        d,n=self.d,self.n
        A=n-U
        tl,tu=L/d,U/d
        mid=(tl+tu)/2
        G=self.g(mid)
        slope=G-self.k*mid/(1-2*mid)**2
        Hmax=max(d*mid*G+slope*(T-d*mid) for T in (L,U))
        Hmin=min(L*self.g(tl),U*self.g(tu))
        if Hmax<=A*self.s0:
            return ()
        # Before entering the T subdivision certify() has verified
        # that every undischarged profile has one high label.
        top=self.top
        bottom=tl
        for _ in range(8 if A>=2 and top>bottom else 0):
            z=(top+bottom)/2
            if self.exclude(A,z,top):
                top=z
            else:
                bottom=z
        return hi(Hmax),lo(Hmin),hi(top)

    def cap(self,L,U,top,dev,loss):
        n,d,k=self.n,self.d,self.k
        tl,tu=L/d,U/d
        if top<=tl or n-U<2:
            return top
        lower=tl
        zhi=U*tu/(1-2*tu)+loss/k
        diff=2*top*(1-top)/(1-2*top)**2
        sq=zhi*zhi/d+diff*diff*dev
        zlo=ZERO
        for _ in range(3):
            err=sqrt(dev*max(0,sq-zlo*zlo/d))
            cand=lo((L*tl-F(n-1,d-n+1)*(dev+2*err))/(1-2*tl))
            if cand<=zlo:
                break
            zlo=cand
        for _ in range(8):
            z=(lower+top)/2
            extra=max(0,(z-tu)*zlo-err)
            if self.exclude(n-U,z,top,tl,tu,dev,extra):
                top=z
            else:
                lower=z
        return hi(top)

    def water(self,L,U,loss0,loss1,Hmax,x,y,correction=ZERO):
        b,d,n=self.b,self.d,self.n
        e=self.g(y)
        u=self.g(x)
        p=self.waterP
        # g(T/d)/(1-T/n) is a decreasing linear-fractional factor
        # times an increasing reciprocal. Bound the two separately.
        low=(self.eta-(1-b/n)*U/d)/((1-U/n)*(1-2*L/d))
        high=(self.eta-(1-b/n)*L/d)/((1-L/n)*(1-2*U/d))
        # One fixed center coefficient throughout the box, Section 22.1.
        c=F(5)
        upper=(Hmax-loss0)/(n-U)
        if e<=0 or upper<=0:
            return False
        if n*b+p>=c:
            v=max(ZERO,(4*b*b/(e+upper)**2-self.waterA)/(n*b+p))
            c=p+(c-p)/(1+F(3,2)*v)
        for loss in (loss0,loss1):
            s=(Hmax-loss)/(n-U)
            E=Hmax*high+(self.eta-u-2*low)*loss+loss**2/(n-U)-correction
            if s<0:
                return False
            # Convex in sigma and, at either affine endpoint for sigma,
            # convex in the loss as well.
            if E<0:
                return False
            for a in (max(ZERO,self.s0),s):
                if a<self.s0:
                    continue
                P=e+a
                N=e-a
                if (1+p/(n*b))*E+(self.waterA*P*P+c*N*N)/(4*b)>b:
                    return False
        return True

    def pi(self,L,U,w,W,j):
        d,n,b=self.d,self.n,self.b
        a=self.k+((2*j+1)*(1+b/n)-2*b)/d
        c=j*(b+F(j+1,d))
        x=min(U,max(L,c/a))
        f=(a*x-2*c)*x+j*(j+1)
        # A negative value here just means this enclosing interval
        # gives no useful lower estimate.
        v=f/(1-2*(L if f>=0 else U)/d)
        z=2*L-2*j-1
        return v+z*(w if z>=0 else W)

    def evaluate(self,L,U,w,W,div=3,verbose=False,ybox=None,wide=False,xcap=None):
        n,d,b,k=self.n,self.d,self.b,self.k
        if L>=d*self.theta:
            return 'capacity'
        U=min(U,d*self.theta)
        tb=self.tbox(L,U)
        if not tb:
            return 'capacity'
        Hmax,Hmin,top=tb
        tl,tu=L/d,U/d
        W=min(W,Hmax-(n-U)*self.s0)
        if W<w:
            return 'capacity'
        U2=min(U,d*top)
        if U2<L:
            return 'capacity'
        hu,hl=Hmax-w,max(Hmin-W,(n-U)*self.s0)
        if hu<hl:
            return 'capacity'
        dev=hi(W*(1-2*tl)**2/k)
        y=max(ZERO,tl-dev-sqrt(dev*dev+dev*(1-2*tl)))
        x=min(top,tu-dev+sqrt(dev*dev+dev*(1-2*tl)))
        if xcap is not None:
            x=min(x,xcap)
        if hasattr(self,'extreme'):
            x,y=self.extreme(L,U,dev,x,y)
        loss_y=ZERO
        if ybox:
            yl,yu=ybox
            y=max(y,yl)
            if y>yu:
                return 'capacity'
            if yu<tl:
                loss_y=k*(tl-yu)**2/((1-2*tl)**2*(1-2*yu))
                if loss_y>W:
                    return 'capacity'
                dx=hi((W-loss_y)*(1-2*tl)**2/k)
                x=min(x,tu-dx+sqrt(dx*dx+dx*(1-2*tl)))
        else:
            yu=tu
        dev=hi(dev*(1-2*y))
        if x<tl:
            return 'capacity'
        correction=max(ZERO,self.g(yu)-self.g(x))*loss_y
        if hasattr(self,'spread_cut'):
            correction=self.spread_cut(L,U,w,W,x,y,yu,correction)
        if self.water(L,U,w,W,Hmax,x,y,correction):
            return 'water'
        if L<4 or U-L>2 or W-w>F(1,2):
            return None
        x=self.cap(L,U,x,dev,W)
        if hasattr(self,'repeat_cap'):
            x=self.repeat_cap(L,U,x,y,w,W)
        if ybox and hasattr(self,'trim_cap'):
            x=self.trim_cap(L,U,x,y,yu,w,W)
        if x<tl:
            return 'capacity'
        correction=max(ZERO,self.g(yu)-self.g(x))*loss_y
        if hasattr(self,'spread_cut'):
            correction=self.spread_cut(L,U,w,W,x,y,yu,correction)
        if self.water(L,U,w,W,Hmax,x,y,correction):
            return 'water'
        G0=max(self.g(tu)-W/L,hl/U)
        G1=min(self.g(tl)-w/U,hu/L)
        B0=1-b/n-2*G1
        if B0<=0 or G0>G1:
            return None
        Xi=hi((self.eta-self.g(x))*W-w*w/U-correction)
        if Xi<0:
            return 'capacity'
        Dlo=hl-b*(1-L/n)
        Dhi=hu-b*(1-U/n)
        if Dlo<=0:
            return None
        Plo=L*(1-self.g(tl))+w
        Phi=U*(1-self.g(tu))+W
        # V=b*C-H^2 and F_2=P(P-1)+V.
        Cm=min(U,max(L,F(n,2)))
        Vhi=b*Cm*(1-Cm/n)-hl*hl
        Vlo=b*min(L*(1-L/n),U*(1-U/n))-hu*hu
        if Vlo<0:
            return None
        if Plo<=4 or Phi-Plo>1:
            return None
        C=hi(Xi/(L*L*k*(1-2*x/L)**2))
        shape=getattr(self,'shape_type',Shape)(
            L,U,x,y,self.g,G0,G1,B0,1-b/n-2*G0,C,Xi,d,dev,div)
        shape.separate=getattr(self,'separate',False)
        if verbose:
            print('state',*(float(z) for z in (L,U,w,W,x,y,Xi,Plo,Phi,Vlo,Vhi,Dlo,Dhi)))
        def qbounds(a,sgn):
            if sgn<0:
                q0=1+(Plo-1+Vlo/Phi)/(1+Dhi/(Plo*a))
                q1=1+(Phi-1+Vhi/Plo)/(1+Dlo/(Phi*a))
            else:
                if a*Plo<=Dhi:
                    return None
                q0=1+(Plo-1+Vlo/Phi)/(1-Dlo/(Phi*a))
                q1=1+(Phi-1+Vhi/Plo)/(1-Dhi/(Plo*a))
            return floor(q0),ceil(q1)
        def admissible(a0,a1,v0,v1):
            if not v0 or not v1 or v0[0]<2 or v1[1]>n:
                return False
            J=range(*v0)
            K=range(*v1)
            if not J or not K:
                return False
            pi={j:self.pi(L,U,w,W,j) for j in set(J)|set(K)}
            for j in J:
                for l in K:
                    diff=F(1,j+1)-F(1,l+1)
                    lhs=a1*pi[j]/(j*(j+1))+a0*pi[l]/(l*(l+1))
                    rhs=2*(Dhi if diff>=0 else Dlo)*diff
                    if lhs<rhs:
                        if not shape.separate:
                            return False
                        aa=(a1/(j*(j+1))+a0/(l*(l+1)))/(a0+a1)
                        bb=(a1/(j+1)+a0/(l+1))/(a0+a1)
                        if self.gap(L,U,w,W,aa,bb,-diff/(a0+a1))<0:
                            return False
            return True
        if Vlo>F(1,4):
            gain=sqrt(1+Dhi*Dhi/(Vlo-F(1,4)))
            a0=gain+1
            a1=max(F(1,2),gain-1)
            v0,v1=qbounds(a1,-1),qbounds(a0,1)
            if (admissible(a0,a1,v0,v1) and
                shape.check(*v0,-a0) and shape.check(*v1,a1)):
                return 'direct'
        if hasattr(self,'extension'):
            mode=self.extension(shape,L,U,w,W,Plo,Phi,Vlo,Vhi,Dlo,Dhi,
                                admissible,qbounds,wide,verbose,
                                (x,y,yu,loss_y,hl,hu))
            if mode is not False:
                return mode
        if wide:
            return None
        a0=shape.capacity(floor(Plo)-1,ceil(Phi),-1)
        a1=shape.capacity(floor(Plo),ceil(Phi)+1,1)
        if not a0 or not a1:
            return None
        for _ in range(3):
            v0,v1=qbounds(a1,-1),qbounds(a0,1)
            if not v0 or not v1 or v0[0]<2 or v1[1]>n:
                return None
            ok0=shape.check(*v0,-a0)
            ok1=shape.check(*v1,a1)
            if ok0 and ok1:
                break
            if not ok0:
                a0=shape.capacity(*v0,-1)
            if not ok1:
                a1=shape.capacity(*v1,1)
            if not a0 or not a1:
                return None
        else:
            return None
        if verbose:
            print('tilts',float(a0),float(a1),v0,v1)
        return 'layers' if admissible(a0,a1,v0,v1) else None

    def refine(self,L,U,w,W,div=4,steps=3,verbose=False):
        # Restore the lost contribution from one minimum coordinate.
        # Traversal is from the smallest possible minimum upwards.
        tl,tu=L/self.d,U/self.d
        dev=hi(W*(1-2*tl)**2/self.k)
        y=max(ZERO,tl-dev-sqrt(dev*dev+dev*(1-2*tl)))
        stack=[(y,tu,steps)]
        counter=Counter()
        while stack:
            a,b,depth=stack.pop()
            mode=self.evaluate(L,U,w,W,div=div,ybox=(a,b),wide=depth>=steps)
            if mode:
                counter['y-'+mode]+=1
            elif depth:
                mid=(a+b)/2
                stack.extend(((mid,b,depth-1),(a,mid,depth-1)))
            else:
                if verbose:
                    print('unresolved y range',float(a),float(b))
                    self.evaluate(L,U,w,W,div=div,ybox=(a,b),verbose=True)
                return False
        self.stats.update(counter)
        return True

    def unique(self):
        # If a second high label exists, remove it as well as the
        # anchor. The remaining d-1 labels contain every low label.
        z=self.geometry
        m,n=self.d-1,self.n
        cut=Fraction(self.cut)
        stack=[(1/(2*z.lam),Fraction(n),11)]
        cap=cut
        while stack:
            a,c,depth=stack.pop()
            if z.exchange(a,c,cut) is not None:
                continue
            M=1/(4*z.lam-1/a)
            if z.level(self.d,max(M,z.tau),n-c):
                continue
            if a>=2 and M<HALF:
                l,u=cut,M
                for _ in range(8):
                    xx=(l+u)/2
                    if self.exclude(num(a),num(xx),num(u)):
                        u=xx
                    else:
                        l=xx
                M=u
            def succeeds(M):
                L=max(Fraction(),n-c-M)
                if L>m*M:
                    return True
                end=z.theta
                if getattr(self,'limited_high',False) and M<Fraction(1,2):
                    cap=-z.g(M)
                    if cap<=z.coarse:
                        return True
                    # Under the second-high assumption tau<=M. Every
                    # admissible water quadratic is convex on [0,cap].
                    threshold=max((-(aa*cap*cap+bb*cap+cc)/(n*cap)
                                   for aa,bb,cc in z.terms if cc<=0),
                                  default=Fraction(0))
                    if threshold>=z.e:
                        return True
                    if threshold>0:
                        end=(z.e-threshold)/(1-z.bb/n-2*threshold)
                t=min(end,L/m)
                return (z.test(Fraction(),t,m*M-L,n*M,n+m*M-L)
                        and (t>=end or z.test(t,end,Fraction(m),Fraction(n),Fraction(m))))
            if succeeds(M):
                cap=max(cap,M)
                continue
            if depth<=9:
                l,u=cut,M
                for _ in range(5):
                    x=(l+u)/2
                    if z.exchange(a,c,x) is not None:
                        u=x
                    else:
                        l=x
                if succeeds(u):
                    cap=max(cap,u)
                    continue
            if not depth:
                self.stats['uniqueness-gap']+=1
                return False
            mid=(a+c)/2
            stack.extend(((a,mid,depth-1),(mid,c,depth-1)))
        self.top=min(num(z.tau),hi(num(cap)))
        self.stats['second-high']+=1
        return True

    def certify(self,depth=30,limit=20000,verbose=False,dispatch=None):
        z=self.geometry
        mode=z.certify(Fraction(self.cut),depth=12)
        if mode=='whole':
            self.stats['whole']+=1
            return True
        if mode!='exchange' and not (mode=='gap' and self.unique()):
            self.stats[mode]+=1
            return False
        assert self.top<HALF and self.g(self.cut)+self.s0>=0
        L=ZERO
        U=min(self.d*self.theta,self.n-self.c0)
        stack=[(L,U,ZERO,U*self.eta,0)]
        if dispatch is not None:
            return dispatch(self,stack,depth,limit)
        return self.visit(stack,depth,limit,verbose)

    def visit(self,stack,depth,limit,verbose=False,quantum=0):
        while stack:
            if quantum and self.stats['nodes']>=quantum:
                return True
            L,U,w,W,r=stack.pop()
            self.stats['nodes']+=1
            tbox=self.tbox(L,U)
            if not tbox:
                self.stats['capacity']+=1
                continue
            W=min(W,tbox[0]-(self.n-U)*self.s0)
            mode=self.evaluate(L,U,w,W,div=4,wide=(U-L>F(1,3) or W-w>F(1,50)))
            if mode is None and r>=14 and (r%3==2 or r>=depth-2):
                if self.refine(L,U,w,W,div=8 if r>=depth-2 else 4,
                               steps=6 if r>=depth-2 else 3):
                    mode='refine'
            if mode:
                self.stats[mode]+=1
                self.stats['depth']=max(self.stats['depth'],r)
                continue
            if r>=depth or self.stats['nodes']>limit:
                self.fail=(L,U,w,W)
                if verbose:
                    print('failed box',*(float(z) for z in self.fail))
                    self.evaluate(*self.fail,div=12,verbose=True)
                    self.refine(*self.fail,div=12,steps=7,verbose=True)
                return False
            if U-L>20*(W-w) or U-L>2:
                mid=(L+U)/2
                stack.extend(((L,mid,w,W,r+1),(mid,U,w,W,r+1)))
            else:
                mid=(w+W)/2
                stack.extend(((L,U,mid,W,r+1),(L,U,w,mid,r+1)))
        return True


class Shape:
    def kernel_factor(self,k0,k1):
        if k0!=k1 or k0>=self.d or not getattr(self,'trace_bound',False):
            return ONE
        return min(ONE,1-F(k0,self.d)+min(F(1,k0),F(1,2*k0)+F(1,self.d-k0)))

    def __init__(self,L,U,x,y,g,G0,G1,B,Bhi,C,Xi,d,dev,div):
        self.B=lo(B)
        self.Bhi=hi(Bhi)
        self.C=C
        self.x=hi(x/L)
        self.energy=hi(Xi/L)
        self.d=d
        self.var=hi(dev*x/L**3)
        self.v2=hi(dev/L**2)
        self.parts=[]
        for i in range(div):
            a=y+(x-y)*i/div
            c=y+(x-y)*(i+1)/div
            self.parts.append((lo(a/U),hi(c/L),lo(G0-g(a)),hi(G1-g(c))))

    def check(self,k0,k1,lam):
        if k1>k0 and getattr(self,'separate',False):
            return all(self.check(k,k,lam) for k in range(k1,k0-1,-1))
        M=self.x*k1
        if M>=HALF or k0<=4:
            return False
        B=self.B
        C=self.C
        D=B+2*min(0,lam*C)
        Dhi=self.Bhi+2*max(0,lam*C)
        if D<=0:
            return False
        gain=max(abs(1+lam),abs(1+lam/(1-2*self.x)))/D
        e2=gain*gain*self.energy
        ez=(k1-1)*e2
        zl,zu=ZERO,ZERO
        ml,mu=ONE,ZERO
        dm=ONE
        R=ZERO
        extra=(getattr(self,'mixed',False) and lam>=0 and k1==k0)
        if extra:bins=[]
        for y,x,l,h in self.parts:
            A=1+lam/(1-2*y)
            B1=1+lam/(1-2*x)
            cost=-2*lam*C*(1-x)/(1-2*x)
            rl=min(A*l,A*h,B1*l,B1*h)+min(0,cost)
            ru=max(A*l,A*h,B1*l,B1*h)+max(0,cost)
            rl/=D if rl<0 else Dhi
            ru/=D if ru>0 else Dhi
            if rl<=-HALF or k1*x*(1+ru)>=1-M/k1:
                return False
            m=k1*x
            if extra:bins.append((k0*y,m,rl,ru))
            R=max(R,-rl)
            center_m=min(m,(1+ru)/(2*(1+2*ru)))
            if center_m*((1+ru)-center_m*(1+2*ru))>HALF*(1-M/k1):
                return False
            low=1-m+(1-2*m)*rl
            high=1-m+(1-2*m)*ru
            dm=min(dm,low)
            zl=min(zl,rl/low)
            zu=max(zu,ru/high)
            ml=min(ml,k0*y*(1+2*rl)/(1+rl))
            mu=max(mu,m*(1+2*ru)/(1+ru))
        if mu>=1:
            return False
        ez/=dm
        if R>0:
            alpha=1-M
            gamma=1-2*M
            ez=min(ez,(k1-1)*e2*alpha/((alpha-gamma*R)*(alpha+gamma*e2/R)))
        if ez>=1:
            return False
        Bmin=max(ZERO,k0*(F(1,self.d)-2*sqrt(self.var*e2)))
        Bmax=min(M,k1*(F(1,self.d)+self.v2+2*sqrt(self.var*e2)))
        if Bmax<Bmin:
            return False
        T=k0*(1-Bmax)/(1-Bmax/k0)
        if T<=4:
            return False
        osc=1/(1-mu)-1/(1-ml)
        ym=max(1/(1-mu)-1/(1-Bmin),1/(1-Bmax)-1/(1-ml))
        a=(1-F(1,k1))*(1-Bmin/k1)/(1-ez)
        neg=(1-F(1,k1))*(1-Bmin)
        ee=ez/(1-ez)
        power=T*quartic_root(T)
        mass=self.kernel_factor(k0,k1)
        for A,B,P,c,K in getattr(self,'rows',ROWS):
            if neg*osc**2*max(mass,F(K,k0))>c*(1-4/T):
                continue
            factor=A+B/power
            s=min(factor*zu/(5+factor),max(factor*zl/(5+factor),(zu+zl)/2))
            radius=a*max(zu-s,s-zl)**2+neg*ym*ym/k0
            if factor*radius+5*a*s*s+P*ee/T<=1:
                return True
        if extra:
            return self.shear(bins,k0,ml,mu,Bmin,Bmax,T,ez,mass,True)
        return False

    def capacity(self,k0,k1,sign):
        low,high=0,16*128
        while high-low>1:
            mid=(low+high)//2
            if self.check(k0,k1,F(sign*mid,128)):
                low=mid
            else:
                high=mid
        return F(low,128)


def verify(path):
    from csv import reader
    with open(path,encoding='ascii') as f:
        rows=reader(f)
        assert next(rows)==['d','n','h']
        cells=[tuple(map(int,row)) for row in rows]
    assert cells==sorted(cells) and len(set(row[:2] for row in cells))==len(cells)
    total=Counter()
    for d,n,h in cells:
        assert d>n>=12
        test=Four(d,n,h)
        assert test.certify(depth=22,verbose=True),(d,n,h,test.stats)
        stats=test.stats
        assert stats['nodes']==2*sum(stats[k] for k in
            ('water','capacity','direct','layers','refine'))-1
        assert stats['direct']+stats['layers']+stats['y-direct']+stats['y-layers']>0
        print('cell',d,n,h,dict(stats),flush=True)
        depth=stats.pop('depth')
        total.update(stats)
        total['depth']=max(total['depth'],depth)
    print('PASS',len(cells),'cells in',len(set(row[0] for row in cells)),
          'dimensions',dict(total),flush=True)


if __name__=='__main__':
    import sys
    from time import monotonic
    from universal_geom_frontier import choose
    if not __debug__:
        raise RuntimeError('Do not use -O')
    if sys.argv[1]=='check':
        verify(sys.argv[2])
    else:
        for pair in sys.argv[1:]:
            start=monotonic()
            d,n=map(int,pair.split(','))
            h=choose(d,n)
            h=0 if h==n else h
            test=Four(d,n,h)
            ok=test.certify(verbose=True)
            print('cell',d,n,h,ok,dict(test.stats),'sec',round(monotonic()-start,3),flush=True)
