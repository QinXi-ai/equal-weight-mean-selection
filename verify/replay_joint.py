"""Exact cover for 9 <= d^(1/3) <= 10 and .67 <= d^(2/3)/n <= .772."""
from anchor_rational import F, spec
import guard_joint_shift as guard


def plan():
    intervals=[('9','9.4','.012','.175',['.67','.7','.72','.735','.749','.758','.772']),
               ('9.4','10','.016','.17',['.67','.71','.735','.755','.772'])]
    end=F(9)
    for L,H,D,c,zs in intervals:
        R,H,D,c=map(F,(L,H,D,c))
        z=list(map(F,zs))
        assert end==R<H and z[0]==F('.67') and z[-1]==spec(9)['z']
        for l,h in zip(z,z[1:]):
            assert l<h
            yield R,H,l,h,D,c
        end=H
    assert end==10


def run():
    print('exact engine',F.__module__,flush=True)
    guard.table()
    area=F(0)
    cnt=ex=0
    for item in plan():
        R,H,l,h,D,c=item
        n,s,_=guard.sector(*item)
        area+=(1/R-1/H)*(h-l)
        cnt+=n
        ex+=s
    assert area==(F(1,9)-F(1,10))*(spec(9)['z']-F('.67'))
    print('PASS joint nine',cnt,ex,'area',area,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    run()
