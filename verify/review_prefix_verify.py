"""Integer-only verification of asymmetric fair-sign prefix witnesses."""
from pathlib import Path
from sys import argv
import json


def verify(item):
    n,u,l=(item[k] for k in ('n','u','l'))
    m=item['m']
    assert all(type(k) is int and k>=1 for k in (n,u,l,*m))
    assert sum(m)==n
    size=len(m)
    first=[0]*size
    gram=[[0]*(i+1) for i in range(size)]
    total=0
    for pattern,w in item['atoms']:
        assert type(w) is int and w>0
        assert len(pattern)==size
        total+=w
        s=0
        for i,t in enumerate(pattern):
            k=m[i]
            assert type(t) is int and -k<=t<=k and (t+k)%2==0
            assert s+(t+k)//2<=u and s+(t-k)//2>=-l
            s+=t
            first[i]+=w*t
            for j in range(i+1):
                gram[i][j]+=w*t*pattern[j]
    assert total>0 and first==[0]*size
    for i,k in enumerate(m):
        assert gram[i]==[0]*i+[total*k]
    return n,u,l,len(item['atoms'])


def replay(path):
    stats=[]
    with Path(path).open() as f:
        for line in f:
            stats.append(verify(json.loads(line)))
    assert stats
    return stats


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    for name in argv[1:] or ['review_prefix_witness_v1.jsonl']:
        stats=replay(name)
        print('PASS',name,'laws',len(stats),'atoms',sum(x[3] for x in stats),
              'bounds (n,u,l)',[row[:3] for row in stats])
