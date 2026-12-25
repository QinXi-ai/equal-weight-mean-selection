"""Replay the two-list certificates, including all prefix end positions.

Only Python's standard library is used.  q=1000 is the score denominator.
"""
from pathlib import Path
from sys import argv
import json


def worst(counts,m,c,sign):
    # A prefix of the singleton list is charged at a coefficient within
    # [-c,1000].  The worst monotone list uses just one switch of value.
    prev=peak=val=0
    for t,n in zip(counts,m,strict=True):
        t*=sign
        highest=prev+(n+t)//2
        lowest=prev-(n-t)//2
        end=prev+t
        # If the coefficient cut is in this block, take all positive
        # symbols first and include all negatives until this block ends.
        val=max(val,(1000+c)*peak-c*lowest,(1000+c)*highest-c*end)
        peak=max(peak,highest)
        prev=end
    return val,peak


def verify(item):
    s,r,c,uc,lc,u,l=(item[k] for k in ('s','r','c','uc','lc','u','l'))
    m=item['m']
    assert all(type(t) is int and t>=0 for t in (s,r,uc,lc,u,l))
    assert type(c) is int and c>=-1000
    assert all(type(t) is int and t>0 for t in m)
    assert sum(m)==s+r and s+r>0
    j=0
    while sum(m[:j])<s:
        j+=1
    assert sum(m[:j])==s
    total=0
    mean=[0]*len(m)
    cross=[[0]*len(m) for _ in m]
    for x,w in item['atoms']:
        assert type(w) is int and w>0 and len(x)==len(m)
        total+=w
        for i,t in enumerate(x):
            assert type(t) is int and abs(t)<=m[i] and (t+m[i])%2==0
            mean[i]+=t*w
            for k,z in enumerate(x):
                cross[i][k]+=w*t*z
        for sign,h,a in ((1,u,uc),(-1,l,lc)):
            v,peak=worst(x[:j],m[:j],max(c,0),sign)
            _,pair=worst(x[j:],m[j:],0,sign)
            assert peak<=a
            assert v+(1000+c)*pair<=1000*h
    assert total>0 and not any(mean)
    for i,row in enumerate(cross):
        assert row==[total*d if i==k else 0 for k,d in enumerate(m)]
    return s,r,c,uc,lc,u,l,len(item['atoms'])


def replay(path):
    out=[]
    for row in Path(path).read_text().splitlines():
        out.append(verify(json.loads(row)))
    assert out
    return out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for name in argv[1:]:
        results=replay(name)
        print("PASS",name,"certificates",len(results),"atoms",sum(r[-1] for r in results),
              "bounds",[r[:-1] for r in results])
