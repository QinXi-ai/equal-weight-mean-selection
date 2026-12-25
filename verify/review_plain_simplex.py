"""Direct enumeration of ordered cumulative masses in unit simplices.

Independent finite coverage check for review_plain_grid.py.  No real
optimisation or difference-bound feasibility tests occur in this program.
"""
from functools import lru_cache
from itertools import combinations,permutations,product
from math import gcd
from sys import argv

from review_plain import lift,union


def check(N=11,U0=8,U1=10000,l=0,h=1500,J=6,k=1,maxgroups=3,dynamic=0,
          custom=None,quiet=False,limit=1,capture=False):
    assert __debug__ and min(N,J,k,maxgroups)>=1 and h>l>=0 and U0>0 and U1>0
    assert all(type(v) is int for v in (N,U0,U1,l,h,J,k,maxgroups))
    d=gcd(l*J,h-l,U1*J*k)
    if capture:
        assert d%(125*J)==0
        unit=d//(125*J)
        labels={r:i for i,r in enumerate(permutations(range(1,J+1)))}
        missing={}
    c=tuple((l*J+(h-l)*j)//d for j in range(J+1))
    w=c[1]-c[0]
    B=U1*J*k//d
    L=N+U0
    parts=[(0,)+w+(J,) for n in range(min(maxgroups,J),0,-1)
           for w in combinations(range(1,J),n-1)]
    parts.sort(key=lambda p:(len(p)>4,sum((v-u)**2 for u,v in zip(p,p[1:]))))
    if custom is not None:
        assert all(p in parts for p in custom)
        parts=custom
    used=[0]*len(parts)
    tested=failed=lookups=flex=0
    for t in range(1,N*k+1):
        @lru_cache(None)
        def adapt(rows,root=False):
            if not rows:
                return tuple(((-B,B),) if t-k*U0<=k*q<=t-1+k*U0 else ()
                             for q in range(L+1))
            high=0 if root else L
            current=[() for _ in range(high+1)]
            for s,(i,a,b) in enumerate(rows):
                rest=rows[:s]+rows[s+1:]
                z=lift(i,k,c[a]*k,c[b]*k,adapt(rest),high)
                for j,row in enumerate(z):
                    current[j]=union(current[j]+row)
            return tuple(current)

        # Let x_j=(J+1)b_j+r_j, 1<=r_j<=J. The difference of two
        # x's, rounded upwards in units of J+1, is a valid grid index
        # for the mass between them. x_0=0 also works.
        def codemask(got):
            mask=0
            for a,b in got:
                a=max(0,a)
                b=min(c[J]*t,b)
                if a<b:
                    mask|=(1<<b)-(1<<a)
            return mask

        @lru_cache(None)
        def allowed(p,indices):
            nonlocal lookups
            lookups+=1
            assert min(indices)>=1 and t<=sum(indices)<=t+len(indices)-1
            return codemask(adapt(tuple(zip(indices,p,p[1:])),True)[0])

        @lru_cache(18000)
        def branch(choices,root):
            if not choices:
                return adapt(())
            high=0 if root else L
            if len(choices)==1:
                return adapt(choices,root)
            windows=[() for _ in range(high+1)]
            for i,a,b in choices:
                rest=tuple(z for z in choices if z[1]>=b or z[2]<=a)
                nextrow=branch(rest,False)
                z=lift(i,k,c[a]*k,c[b]*k,nextrow,high)
                for j,row in enumerate(z):
                    windows[j]=union(windows[j]+row)
            return tuple(windows)

        # The maximal base digit determines t. Generate each ordered
        # tuple once, distinguished by the last occurrence of t-1.
        step=J+1
        pre=[range(r,step*t,step) for r in range(1,J+1)]
        post=[range(r,step*(t-1),step) for r in range(1,J+1)]
        before=tested
        for r in range(1,J+1):
            last=step*(t-1)+r
            for digits in product(*pre[:r-1],*post[r:]):
                x=[0]+sorted(digits)+[last]
                # At a maximum all fractional ranks >= r take value 1.
                # At a minimum all ranks > r take value 1.
                loss=w*(sum(j//step for j in digits)+J-r)
                low=c[J-1]*(t-1)-loss
                high=c[J]*t-loss
                assert 0<=low<high
                todo=(1<<high)-(1<<low)
                tested+=1
                for j,p in enumerate(parts):
                    indices=tuple((x[b]-x[a]+J)//step for a,b in zip(p,p[1:]))
                    todo&=~allowed(p,indices)
                    if not todo:
                        used[j]+=1
                        break
                else:
                    if dynamic:
                        choices=tuple(((x[b]-x[a]+J)//step,a,b)
                                      for a in range(J) for b in range(a+1,J+1))
                        todo&=~codemask(branch(choices,True)[0])
                        if not todo:
                            flex+=1
                            continue
                    failed+=1
                    if capture:
                        bases=tuple(z//step for z in x[1:])
                        rank=tuple(z%step for z in x[1:])
                        rows=missing.setdefault(bases,{})
                        while todo:
                            bit=todo&-todo
                            j=bit.bit_length()-1
                            for cell in range(unit*j,unit*(j+1)):
                                rows[cell]=rows.get(cell,0)|(1<<labels[rank])
                            todo-=bit
                        continue
                    if not quiet:
                        print('uncovered',t,x,low,high,'first cell',
                              (todo&-todo).bit_length()-1,flush=True)
                    if failed>=limit:
                        return False
        assert tested-before==t**J-(t-1)**J
        allowed.cache_clear()
        adapt.cache_clear()
        branch.cache_clear()
    assert tested==sum(used)+failed+flex==(N*k)**J
    if not quiet:
        print('OPEN' if failed else 'PASS','N',N,'s0',U0,'s1',U1,'range',l,h,
              'J',J,'k',k,'groups',maxgroups,'profiles',tested,'windows',lookups,
              'uses',[(p,v) for p,v in zip(parts,used) if v],'flex',flex,
              'failed',failed,flush=True)
    return missing if capture else not failed


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(*map(int,argv[1:]))
