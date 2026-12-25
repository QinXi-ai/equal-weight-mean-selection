"""Exact residual ranges before investigating a lower d^(1/3) band."""
from csv import reader
from fractions import Fraction as F
from sys import argv
from review_band7_cells import cube_floor


def rows(filename,band):
    with open(filename,encoding='utf-8-sig',newline='') as source:
        read=reader(source)
        assert next(read)==['d','lo','hi_empty_means_infinity']
        for d,l,h in read:
            d,l,h=int(d),int(l),int(h) if h else None
            if band**3<=d<(band+1)**3:yield d,l,h


def verify(band,base,*tables):
    band=int(band)
    initial={(d,j) for d,l,h in rows(base,band) for j in range(l,h+1)}
    active=set(initial)
    for file in tables:
        for d,l,h in rows(file,band):
            active-={(k,j) for k,j in active if d==k and l<=j and (h is None or j<=h)}
    print('band',band,'base',base,'tables',*tables,'base count',len(initial))
    total=0
    for i in range(band*8,(band+1)*8):
        sub=sorted((cube_floor(10**12*d*d,n),d,n)
                   for d,n in active if i**3<=512*d<(i+1)**3)
        total+=len(sub)
        print('r',F(i,8),F(i+1,8),'cells',len(sub),
              'lower',sub[0] if sub else '-','upper',sub[-1] if sub else '-')
    assert total==len(active)
    print('PASS residual cells',len(active))
    return active


if __name__=='__main__':
    assert __debug__
    verify(*argv[1:])
