"""Equal score bins, terminal support windows and adaptive activation order."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from sys import argv

from review_positive import prefixes
from review_prefix_activation import supports
from review_positive_guard import root,load,prefix_rows,union,meet,terminal
from review_split_verify import replay


def options(l,h,L):
    cert=replay(root/'review_split_witness_v5.jsonl')
    assert all(c==-227 and a==7 and b==16 and u==6 and v==16
               for _,_,c,a,b,u,v,_ in cert)
    assert 1000*l>=227*h and l<=h
    for r in range(1,L//2+1):
        assert any(s>=L-2*r and m>=r for s,m,*_ in cert)
    assert any(n>=L and u<=6 and v<=16 for n,u,v,_ in prefix_rows())
    a=int(prefixes(L))
    return ((a,a,a,a),(7,16,6,16),(16,7,16,6))


def onestep(mean,weights,previous,last):
    # For two active intermediate bins q counts all previous results.
    # width(q) = q*(h-l)/number_of_bins is known at termination.
    lim=len(previous)
    poss=supports(mean,1)
    bound=min(2*mean+4,lim-1)
    out=[]
    for q in range(1 if last else lim):
        end=min(bound,lim-1-q)
        if end<poss[0][1]:
            out.append(())
            continue
        rows=[tuple((a+weights*x,b+weights*x) for a,b in previous[q+x])
              for x in range(end+1)]
        # If all windows are single intervals and both endpoints increase,
        # the intersection for an integer [A,B] uses only B and A.
        if all(len(row)==1 for row in rows) and all(
                rows[j][0][0]<=rows[j+1][0][0] and rows[j][0][1]<=rows[j+1][0][1]
                for j in range(end)):
            got=union((rows[b][0][0],rows[a][0][1]) for a,b in poss if b<=end)
        else:
            tmp=[]
            for a,b in poss:
                if b>end:
                    continue
                cur=rows[a]
                for j in range(a+1,b+1):
                    if not cur:
                        break
                    cur=meet(cur,rows[j])
                tmp.extend(cur)
            got=union(tmp)
        out.append(got)
    return tuple(out)


def check(U0=20,U1=20000,N=30,NH=F('.1'),l=180,h=790,g=1640,
          beta=F('.00494'),L=42,quiet=False,limit=20):
    """Three bins. The score scale is 30000 and count means have unit mesh."""
    assert __debug__ and 0<NH<=1 and l>=0 and 0<h<=g<10000
    assert type(NH) is F and type(beta) is F and 0<beta
    charge=load(beta,h,g,L,2)
    assert charge<=1
    policies=options(l,h,L)
    c=(3*l,2*l+h,l+2*h)
    width=h-l
    total=0
    solved=[0]*6
    failures=0
    for H in range(2,-1,-1):
        @lru_cache(None)
        def base(n):
            low=n-3
            high=min(N,n+min(NH,N-low))
            raw=terminal(low,high,H,L,3*h,3*g,1,U0,3*U1,policies)
            return tuple(union((x*width-v,-u) for u,v in win)
                         for x,win in enumerate(raw))

        @lru_cache(2200)
        def final_bin(n,z,t):
            return onestep(z,t,base(n),False)

        for i in range(1,N+1):
            for j in range(1,min(N,N+1-i)+1):
                for k in range(1,min(N,N+2-i-j)+1):
                    total+=1
                    bins=(i,j,k)
                    n=sum(bins)
                    high=min(NH,N+3-n)
                    lo=sum((t-1)*w for t,w in zip(bins,c))-3*H*g
                    hi=sum(t*(w+width) for t,w in zip(bins,c))+3*high*g-3*H*h
                    assert lo<=hi
                    result=()
                    order=(0,1,2)
                    pri=tuple(sorted(order,key=lambda r:bins[r]))
                    orders=dict.fromkeys((order,order[::-1],pri,pri[::-1],*permutations(order)))
                    for pos,(x,y,z) in enumerate(orders):
                        tail=final_bin(n,bins[z],c[z])
                        part=onestep(bins[y],c[y],tail,False)
                        start=onestep(bins[x],c[x],part,True)[0]
                        result=union(result+start)
                        if any(a<=lo and hi<=b for a,b in result):
                            solved[pos]+=1
                            break
                    else:
                        failures+=1
                        if not quiet and failures<=4:
                            print('uncovered',H,bins,(lo,hi),result,flush=True)
                        if failures>=limit:
                            return failures
        if not quiet:
            print("progress H",H,total,solved,failures,flush=True)
        base.cache_clear()
        final_bin.cache_clear()
    assert total==3*N*(N+1)*(N+2)//6
    assert total==sum(solved)+failures
    if not quiet:
        print('PASS' if not failures else 'OPEN','positive three bins',N,NH,l,h,g,
              'L',L,'load',charge,'per million',-int((-charge*10**6)//1),
              's0',F(U0,2),'s1',F(U1,20000),'boxes',total,
              'activation orders',solved,'failures',failures,'policies',policies)
    return failures


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert check(*map(int,argv[1:]))==0
