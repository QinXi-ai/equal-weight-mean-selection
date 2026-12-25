"""Exact envelopes of integer cells still outside the supplied interval lists."""
from collections import defaultdict
from csv import reader
from fractions import Fraction as F
from sys import argv


def candidates(*tables):
    by_d=defaultdict(list)
    for table in tables:
        with open(table,encoding='utf-8-sig',newline='') as source:
            rows=reader(source)
            assert next(rows)==['d','lo','hi_empty_means_infinity']
            for d,lo,hi in rows:
                d,lo=int(d),int(lo)
                hi=int(hi) if hi else None
                assert lo>=1 and (hi is None or lo<=hi)
                by_d[d].append((lo,hi))
    for d in range(343,512):
        covers=by_d[d]
        last=min(lo for lo,hi in covers if hi is None)
        assert last>0
        for n in range(1,last):
            if 1000**3*d*d>(823*n)**3:continue
            if any(lo<=n and (hi is None or n<=hi) for lo,hi in covers):continue
            yield d,n


def cube_floor(m,q=1):
    assert m>=0 and q>0
    a,b=0,1
    while (b*q)**3<=m:b*=2
    while b>a+1:
        c=(a+b)//2
        if (c*q)**3<=m:a=c
        else:b=c
    assert (q*a)**3<=m<(q*(a+1))**3
    return a


def missing(*tables,base='remaining_v4.csv'):
    """Intersect finite-table gaps with the specified previous synthesis."""
    with open(base,encoding='utf-8-sig',newline='') as source:
        rows=reader(source)
        assert next(rows)==['d','lo','hi_empty_means_infinity']
        pool={(int(d),j) for d,l,h in rows for j in range(int(l),int(h)+1)}
    return pool.intersection(candidates(*tables))


def sectors(*tables,unit=8,scale=10**4,base=None):
    groups=defaultdict(list)
    cells0=missing(*tables,base=base) if base else set(candidates(*tables))
    for d,n in sorted(cells0):
        k=cube_floor(unit**3*d)
        j=cube_floor(scale**3*d*d,n)
        assert 7*unit<=k<8*unit and 0<=j<scale
        groups[k].append((j,d,n))
    print('intervals',tables,'onset z>823/1000','base',base,flush=True)
    number=0
    for k,cells in sorted(groups.items()):
        lo,hi=min(cells),max(cells)
        left=F(lo[0],scale)
        right=F(hi[0]+1,scale)
        assert all(left**3*n**3<=d*d<right**3*n**3 for _,d,n in cells)
        number+=len(cells)
        print('r',F(k,unit),F(k+1,unit),'cells',len(cells),'min',lo,'max',hi,
              'z',left,right,flush=True)
    assert number==len(cells0)
    print('PASS candidate envelopes',number)
    return groups


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if len(argv)>1 and argv[1]=='remaining':
        sectors(*argv[3:],base=argv[2])
    else:
        sectors(*(argv[1:] or ['finite_bridge_complete_12.csv']))
