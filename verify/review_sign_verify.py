"""Independent integer replay.  Only the Python standard library is needed."""
from fractions import Fraction
from json import loads
from pathlib import Path
from sys import argv


def check(item):
    n,h,atoms=(item[k] for k in ('n','h','atoms'))
    assert type(n) is type(h) is int and 1<=h<=n
    total=0
    corr=[0]*n
    peak=0
    for pattern,w in atoms:
        assert type(w) is int and w>0 and isinstance(pattern,str)
        bits=int(pattern,16)
        assert 0<=bits<2**n
        s=[2*((bits>>i)&1)-1 for i in range(n)]
        double=s+[-x for x in s]
        total+=w
        for t in range(n):
            shifted=double[t:t+n]
            z=sum(shifted)
            peak=max(peak,abs(z))
            corr[t]+=w*sum(x*y for x,y in zip(s,shifted))
    assert total>0 and corr==[n*total]+[0]*(n-1)
    assert peak<=h
    return n,peak,len(atoms)


def replay(path,required=None):
    assert __debug__
    values={}
    atoms=0
    for row in Path(path).read_text(encoding='utf8').splitlines():
        n,h,m=check(loads(row))
        assert n not in values
        values[n]=h
        atoms+=m
    if required is not None:
        assert set(values)==set(range(1,required+1))
    print("PASS",path,"sizes",len(values),"atoms",atoms,"largest n",max(values),flush=True)
    print("bounds",','.join(f'{n}:{values[n]}' for n in sorted(values)),flush=True)
    for shift in (0,1,2):
        limit=max(Fraction(max(0,h-shift)**2,n) for n,h in values.items())
        print("max (h -",shift,")_+^2/n =",limit,flush=True)
    return values


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    replay(argv[1],int(argv[2]) if len(argv)>2 else None)
