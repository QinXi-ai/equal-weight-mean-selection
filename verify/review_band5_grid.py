"""Joint subdivision of (B, y, exceptional mass fraction, chi) with exact volume."""
from collections import Counter
from sys import argv
from time import monotonic
from anchor_rational import F,hi
import review_band5_signed as signed
import review_band6_chi as chi
import review_band6_axis as runner

g=signed.g
focus=tuple(map(F,('1.093265','.265916','.96875','.283')))


def inner(b,debug=False):
    a,c=b[6:]
    if a==g.capBackup[0] and c==g.ubChi:
        return g.box(*b[:6],debug=debug)
    old=g.truT
    try:
        with chi.restrict(a,c) as inside:
            g.truT=max(old,(1-c)/g.stz)
            return g.box(*b[:6],debug=debug) if inside else {}
    finally:g.truT=old


def verify(depth,limit):
    maximum=g.Vmax-g.quarter+g.defect
    region=F(0),maximum,F(0),g.e,F(0),F(1),g.capBackup[0],g.ubChi
    todo=[(region,0)]
    volume=F(0)
    total=maximum*g.e*(g.ubChi-g.capBackup[0])
    maxima={}
    issues=Counter()
    count=skip=deep=0
    start=monotonic()
    print('region',region,flush=True)
    while todo:
        b,d=todo.pop()
        l,h,a,c,x,y,u,v=b
        reply=inner(b)
        if isinstance(reply,dict):
            volume+=(h-l)*(c-a)*(y-x)*(v-u)
            count+=1
            skip+=int(not reply)
            deep=max(deep,d)
            for k,z in reply.items():
                assert isinstance(z,(F,int))
                maxima[k]=max(maxima.get(k,F(0)),hi(z))
            if count%500==0:
                print('progress',count,skip,deep,'volume',round(float(volume/total),7),
                      'seconds',round(monotonic()-start,2),issues,flush=True)
            continue
        issues[reply]+=1
        if d>=depth or count>=limit:
            vals=inner(b,True)
            if isinstance(vals,dict):vals={k:round(float(z),7) for k,z in vals.items()}
            print('FAIL joint axis',reply,tuple(round(float(z),9) for z in b),
                  d,count,issues,vals,flush=True)
            return False
        size=((h-l)/(h+F('.1')),3*(c-a),y-x)
        spread=3*(v-u) if max(size)<=F('.24') else 0
        size=size+(spread,)
        j=max(range(4),key=size.__getitem__)
        mid=(b[2*j]+b[2*j+1])/2
        pairs=((b[2*j],mid),(mid,b[2*j+1]))
        if focus[j]<mid:pairs=pairs[::-1]
        for pair in pairs:todo.append((b[:2*j]+pair+b[2*j+2:],d+1))
    assert volume==total and type(volume) is F and sum(issues.values())+1==count
    assert all(type(z) is F for z in maxima.values())
    assert maxima.get('ratio',F(0))<=1
    print('PASS joint axis verification','leaves',count,'excluded',skip,'depth',deep,'volume',volume)
    print('outward millionths',{k:int(-((-z*10**6)//1)) for k,z in maxima.items()},flush=True)
    return count,skip,maxima


def run(*args,n=12,r6=False):
    old=runner.axis.verify
    try:
        runner.axis.verify=verify
        print('joint subdivision with signed shift',n,
              'R6' if r6 else f'R{g.fixed_profile.band}' if hasattr(g,'fixed_profile') else 'R5',flush=True)
        return signed.run(*args,n=n,maxsplit=0,r6=r6)
    finally:runner.axis.verify=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[3:],n=int(argv[2]),r6=(argv[1]=='6')):raise SystemExit(1)
