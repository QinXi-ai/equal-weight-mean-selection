"""Certified positive and negative relative edge capacities at failure."""
from fractions import Fraction as F
from sys import argv

from review_local_mass import box, branch, ceil, spec


def verify(R):
    c=spec(R)
    zmax=c['z']
    # Certify b*K_- for the actual b, to allow M up to .60*b/pi.
    target=c['pair']/F('3.52')
    todo=[((F(0),F(1,R),F(0),zmax,l,r),0)
          for l,r in ((F(0),c['T']),(c['T'],F(2)))]
    count=skips=depth=0
    total=peak=F(0)
    while todo:
        vals,d=todo.pop()
        a,h,x,z,l,r=vals
        v=box(*vals,c)
        if isinstance(v,dict):
            if v:
                eta=min(c['g'],h*branch(a,h,x))
                sig=v['sig']
                cross=ceil((eta*sig-(1-eta)*x*a*a)/(1+sig))
            else:
                cross=F(0)
            if cross<=target:
                depth=max(depth,d)
                count+=1
                skips+=int(not v)
                total+=(h-a)*(z-x)*(r-l)
                peak=max(peak,cross)
                continue
        if d>=47:
            print('unresolved',R,tuple(round(float(x),7) for x in vals),
                  'cross',float(cross),'target',float(target),flush=True)
            return False
        assert len(todo)<200 and count<30000
        weights=(8*(h-a),z-x,r-l if l>=c['T'] else 0)
        i=2*max(range(3),key=weights.__getitem__)
        mid=(vals[i]+vals[i+1])/2
        for pair in ((vals[i],mid),(mid,vals[i+1])):
            todo.append((vals[:i]+pair+vals[i+2:],d+1))
    assert total==2*zmax/R
    assert peak<=target
    print('PASS b*K-',R,'boxes',count,'excluded',skips,'depth',depth,'volume',total,
          '1e8 upper',-int((-peak*10**8)//1),'target lower',int(target*10**8),flush=True)
    return True


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for R in (list(map(int,argv[1:])) or [15,18,20,25,30]):
        if not verify(R):
            raise RuntimeError("Current upper bound unresolved")
