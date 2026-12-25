"""Cheap endpoint suggestions from the clipped-water guard, with LP disabled."""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import sys
from finite_bridge_slide import hints,cells
from finite_bridge_regression import Joint,parameters


def target(rec,unit=4000):
    d,n,h,H,m,t,tool=rec
    g=Joint(d,n,parameters(*rec[:5])[0],replay={})
    right=ceil(hints()[d,n]*unit)
    def ok(idx):return g.certify(F(idx,unit),depth=13)=='exchange'
    if not ok(right):
        right+=1
        if not ok(right):return
    left=max(1,int(t*unit))
    if left>=right:return F(right,unit)
    while left+1<right:
        mid=(left+right)//2
        if ok(mid):right=mid
        else:left=mid
    return F(right,unit)


def read_hint(file):
    out={}
    for row in Path(file).read_text(encoding='ascii').splitlines():
        d,n,z,*_=row.split()
        if z!='None':out[int(d),int(n)]=F(z)
    return out


if __name__=='__main__':
    _,prior,source,lo,hi,idx=sys.argv
    path=Path(f'finite_bridge_joint_hints_{idx}.log')
    assert not path.exists()
    for rec in reversed(cells(prior,source,lo,hi)):
        d,n=rec[:2]
        if (d,n) not in hints():continue
        z=target(rec)
        with path.open('a',encoding='ascii') as f:
            print(d,n,z,float(z) if z else '-',float(hints()[d,n]),file=f)
