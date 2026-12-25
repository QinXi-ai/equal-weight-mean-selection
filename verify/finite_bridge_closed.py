"""End the inner proof at a closed, one-sided central interval."""
from fractions import Fraction as F
import sys
from finite_bridge_twin import trial,values,choose,baseline,load_bands
from finite_bridge_tight import width,box,low,high,I,plus,times,mul
from finite_bridge_atomic_rows import TOOLS,shapes
from finite_bridge_strata import parameters,inner


def arcs(P,Q,arcs,G,C,H,r,log):
    wl=width(P[0],I(1))
    if wl is None or not r>0:return
    for _ in range(14):
        if wl>=F(7,10) or r>=F(7,10):return
        rat=box(mul(C,G),H,-wl,r)
        if rat is None or not (rat>0 and rat<1):return
        f=low((1+(1-high(rat)**2).sqrt())/2)
        row=plus(Q[0],times(f-1,arcs[0][1]))
        left=width(row,I(1))
        if left is None:return
        if left<=wl:
            if log is not None:log.append(('closed',wl,r,rat))
            yield wl,r
            return
        wl=left


def strategy(base):
    class Closed:pass
    Closed.closed_right=True
    Closed.arcs=staticmethod(arcs)
    Closed.box=staticmethod(base.box)
    Closed.sharpen=staticmethod(base.sharpen)
    Closed.refine=staticmethod(base.refine)
    return Closed


def search(d,n,debug=False,widths=(23,18,14,11,8,6,4,3),compact=False):
    h=choose(d,n)
    if not 4<=h<n:return
    X,g,p,_=values(d,n,n,h)
    H=h if float(p)>h-.5 else h-1
    m0=min(n,int(float(1+(d-1)/(1+X/n))-1e-10))
    x0=(1-g)/2
    for m in range(m0,max(h,m0-2),-1):
        for H0 in (H,2*h-1-H):
            if parameters(d,n,h,H0,m) is None:continue
            for w in widths:
                z=F(int(float(x0)*(1+w/100)*65536),65536)
                if not z>(H0+1)/(X+H0+1):continue
                for name in (('finite_bridge_tight',) if compact else
                             ('finite_bridge_tight','finite_bridge_gradient','finite_bridge_offset')):
                    rec=d,n,h,H0,m,z,name+'+closed'
                    if debug:
                        from finite_bridge_atomic_shapes import SkipGuard
                        log=[]
                        v=trial(d,n,h,H0,m,z,log,end=n,guard=SkipGuard,fine=strategy(TOOLS[name]))
                        print(d,n,H0,m,w,name.split('_')[-1],v is not None,log[-1][0] if log else '',flush=True)
                        if v is not None:
                            assert inner(*rec)
                            yield rec
                            break
                        if not log or log[-1][0] not in ('deviation','tight','absorb','gradient','offset'):break
                    elif inner(*rec):
                        yield rec
                        break


def collect(path,prior,lo,hi,width):
    old={x[:2] for i in (1,2,3) for x in shapes(f'finite_bridge_atomic_shapes_{i}.csv')}
    base=baseline(prior)
    from csv import writer
    widths=[int(width)]+[w for w in (38,35,32,29,26,23,18,14,10,8,6,4) if w<int(width)]
    goals=[]
    for d,l,r in load_bands('remaining_v4.csv'):
        if not int(lo)<=d<=int(hi):continue
        for n in range(l,r+1):
            if (d,n) in old or choose(d,n)>=n:continue
            if any(a<=n and (b is None or n<=b) for a,b in base.get(d,())):continue
            goals.append((d,n))
    with open(path,'x',encoding='ascii',newline='') as stream:
        wr=writer(stream)
        wr.writerow(('d','n','h','H','m','cap','shape_only'))
        count=0
        for d,n in goals:
            ans=next(search(d,n,widths=widths,compact=d>100),None)
            if ans:
                wr.writerow(ans)
                stream.flush()
                count+=1
    print('shape proposals only',path,len(goals),count,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    if sys.argv[1]=='collect':
        collect(*sys.argv[2:])
        raise SystemExit
    for item in sys.argv[1:]:
        d,n=map(int,item.split(','))
        print(d,n,next(search(d,n,True),None),flush=True)
