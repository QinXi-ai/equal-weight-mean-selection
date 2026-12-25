"""Two-sided exceptional mass test and feedback of the signed displacement."""
from collections import Counter
from sys import argv
from anchor_rational import F,hi,lo,root
import review_band5_signed as signed
import review_band5_cap as cap

g=cap.g
counts=Counter()


def limits(T,Tp,U,Up,m0,m,c,yb,l,h):
    w=T/Up
    W=Tp/U
    left=(w if l>=0 else W)*l
    right=(W if h>=0 else w)*h
    J=yb+W*max(l*l,h*h)
    def small(a,b):
        num=max(0,m0*c-b)**2
        den=J-2*c*a+m*c*c
        if den<=0:
            if den<0 or num:return m+1
            return F(0)
        return lo(num/den)
    return small(left,right),m-small(-right,-left)


def gain(H,Hp,G,Gp,l,h,upper,lower):
    upper=min(upper,hi(Gp+h/(H if h>=0 else Hp)))
    lower=max(lower,lo(G+l/(Hp if l>=0 else H)))
    if lower<=upper:upper=max(upper,-lower)
    return upper,lower


def cross(ul,u,T,Tp,U,Up,H,G,m0,m,yb,l,h):
    p=T/Up-m
    pp=Tp/U-m0
    assert p>0 and pp>=p and F(1,2)<=ul<=u<=1
    v=-(2*ul-1)*p*l/Tp if l>=0 else -(2*u-1)*pp*l/T
    res=max(0,yb-p*max(F(0),l,-h)**2)
    return hi(-(1-u)*m0*G**2+v+u*res/H**2)


class Post(signed.Post):
    def after(self,B0,B1,y0,y1,m0,m,res):
        self.span=None
        self.cut=lo(g.cut*(1-g.fall*y1)*root(max(B0,g.f0**2)))
        self.prepared=False
        return super().after(B0,B1,y0,y1,m0,m,res)

    def reduce(self,n0,n1,z):
        self.span=None
        self.bounds=None
        if not self.rows:return n1,z
        T,Tp,U,Up,H,Hp,G,Gp,m0,m,yb=self.args
        if not self.prepared:
            packed=[]
            for l,h,neg,val in self.rows:
                a,b=limits(T,Tp,U,Up,m0,m,self.cut,yb,l,h)
                packed.append((l,h,min(neg,b),val,a))
            self.rows=packed
            self.prepared=True
        rows=[p for p in self.rows if p[2]>=n0 and p[4]<=min(n1,p[2])]
        counts['filtered']+=len(self.rows)-len(rows)
        if not rows:return None
        l=min(p[0] for p in rows)
        h=max(p[1] for p in rows)
        self.span=l,h
        if g.g>g.Gfloor:
            self.bounds=signed.moments(*self.args,l,h,g.Gfloor,g.g)
        return min(n1,max(p[2] for p in rows)),min(z,max(p[3] for p in rows))

    def gain(self,upper,lower):
        if self.span is None:return upper,lower
        return gain(*self.args[4:8],*self.span,upper,lower)

    def cross(self,ul,u,num):
        if self.span is None:return num
        T,Tp,U,Up,H,Hp,G,Gp,m0,m,yb=self.args
        return cross(ul,u,T,Tp,U,Up,H,G,m0,m,yb,*self.span)

    def __init__(self,*args):
        super().__init__(*args)
        g.signed_cross,g.signed_gain=self.cross,self.gain


def run(*args,**kwargs):
    assert not hasattr(g,'signed_cross')
    old=signed.Post
    try:
        print('two-sided exceptional mass and signed regression',flush=True)
        signed.Post=Post
        return cap.run(*args,**kwargs)
    finally:
        signed.Post=old
        if hasattr(g,'signed_cross'):del g.signed_cross,g.signed_gain
        print('two-sided mass counts',counts,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
