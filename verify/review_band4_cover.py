"""Validate fixed-pair log structure, branch inequalities and volumes.

The arithmetic guard, not the log reader, certifies every box. Reproduce
each log with review_band4_axis.py for a direct verification.
"""
from ast import literal_eval
from csv import writer
from fractions import Fraction as F
from pathlib import Path
from re import sub
from sys import argv


def branch(d,n,b,t):
    linear=1-F(n-1,d)
    valid=b<=linear
    assert max(b,linear,F(n,2*n-1))<=t<1
    for i in range(2,min(n,d//2)+1):
        D=d-2*i+1
        A=i*(2*n*(d-i)-D)
        Q=i*D*(4*(d-i)*n*(n-i)+i*D)
        den=2*n*d*(i-1)
        assert max(0,A-den*t)**2<=Q
        valid|=(A>=den*b and (A-den*b)**2>=Q)
    assert valid


def leaf(tokens,limit,measure):
    assert tokens[::2]==['leaves','excluded','depth',measure]
    count,skipped,depth=map(int,tokens[1:-1:2])
    vol=F(tokens[-1])
    assert 0<=skipped<count and 0<=depth<=limit and vol>0
    return count,skipped,depth,vol


def record(path):
    lines=Path(path).read_text(encoding='utf-8-sig').splitlines()
    assert lines and not any(mark in line for mark in ('FAIL','Traceback','Error','DIAGNOSTIC')
                             for line in lines)
    def one(prefix):
        hits=[line.removeprefix(prefix) for line in lines if line.startswith(prefix)]
        assert len(hits)==1,(path,prefix,len(hits))
        return hits[0]
    fields=one('target ').split()
    d,n=map(int,fields[:2])
    R,S,x,z,b,t,E=map(F,fields[2:])
    assert 64<=d<216 and 3<=n<d and R**3<=d<S**3 and (x*n)**3<=d*d<=(z*n)**3
    assert R>0 and x>0 and S-R==F(1,10000) and x*n<=R**2 and S**2<=z*n
    band=4 if d<125 else 5
    assert band<=R<S<=band+1 and E>=(1-b)*S
    assert (F('.78')<=x<z<=F('.94') if band==4 else F('.787')<=x<z<=F('.856'))
    branch(d,n,b,t)
    assert literal_eval(one('integer pairs 1 '))==[(d,n)]
    assert tuple(map(F,one('integer adjacent bounds ').split()[:2]))==(b,t)
    refined=any(line.startswith('PASS finite peak ') for line in lines)
    if refined:
        first=one(f'PASS finite peak {d} {n} ').split()
        assert first[::2]==['theta','w','sigma','J']
        theta,w,sigma,J=map(F,first[1::2])
        u=1-b/n
        c=F(n,d)
        theta0=(1-b)/u
        assert 0<w<theta0<=theta<F(2,5) and theta0<=F(n,d+1) and c<F(1,2)
        assert 2*c*w-(2*c+1-2*theta0)*w*w-c*theta0>=0
        assert min((1-b)/(1-2*theta0),u*w*w/(c-2*w*w))<=sigma
        proof=one(f'PASS quartic {d} {n} delta ').split()
        delta=F(proof[0])
        q=leaf(proof[1:],36,'length')
        old,new=map(F,one('scaled defect ').split())
        assert 0<delta<=F('.02') and q[-1]==1 and 0<new==min(old,delta*S**2)
    else:
        first=one(f'PASS preliminary {d} {n} ').split()
        assert first[::2]==['theta','sigma','J']
        theta,sigma,J=map(F,first[1::2])
        assert 0<(1-b)/(1-t/n)<=theta<F(2,5) and (1-b)/(1-2*((1-b)/(1-t/n)))<=sigma
    assert 0<J<=(1-1/(2*b*n-1)**2)/4 and (1-b+sigma)**2<4*b*b*J
    assert t/n+max(1-b,sigma)**2<b*b and 3*b>1+sigma and E<2*(1-t/n)
    w=leaf(one(f'PASS fixed water ({d}, {n}) ').split(),45,'length')
    assert w[-1]==2
    p,sm,ax=[literal_eval(line.removeprefix('outward millionths ')) for line in lines
             if line.startswith('outward millionths ')]
    assert all(type(v) is int for row in (p,sm,ax) for v in row.values())
    assert p['scale']==10**6*band
    if refined:assert p['defect']==-((-old*10**6)//1)
    small=one('PASS small ').split()
    assert tuple(map(F,small[:5]))==(R,S,x,z,F('.16'))
    cut,fall=map(F,small[5:7])
    assert small[7]=='e' and 0<F(small[8])<=F('.625')
    assert small[-4::2]==['k','H'] and F(small[-3])==F('.208') and F(small[-1])>=1
    v=leaf(small[9:-4],54,'volume')
    low=2-v[-1]/((1/R-1/S)*(z-x)*F('10.5'))
    assert 0<low<2 and (low*10**6)//1==p['T']
    assert sm['T0']>=10**6 and 0<sm['M/T']<=10**6 and 0<sm['ratio']<=10**6
    first=one('BEGIN axis ').split()
    last=one('END axis ').split()
    assert first[:8]==last[:8] and last[7:10]==['mean','passed','True']
    assert tuple(map(F,first[:4]))==(R,S,x,z) and F(first[4])>0
    assert tuple(map(F,first[5:7]))==(cut,fall) and cut>=F('.16') and 0<=fall<1
    assert cut*(1-F('.625')*fall)>=F('.16')*(1-F('.625')/4)
    assert cut**2*(1-F('.625')*fall)>=F('.16')**2*(1-F('.625')/4)
    parts,flag=one('joint subdivision with signed shift ').split()
    assert int(parts)>0 and flag==f'R{band}'
    one('finite profile rows ')
    one('signed checks ')
    one('triangle counts ')
    region=sub(r'(?:mpq|Fraction)\((-?\d+),\s*(\d+)\)',r'"\1/\2"',one('region '))
    l,h,y,Y,m,M,c,C=map(F,literal_eval(region))
    assert l==y==m==0 and M==1 and 0<h<=F('10.5') and 0<Y<=F('.625') and 0<c<C<=1
    assert C==1-low*x
    a=leaf(one('PASS joint axis verification ').split(),64,'volume')
    assert a[-1]==h*Y*(C-c) and 0<ax['ratio']<=10**6
    assert max(ax['X'],ax['R'])<=500000 and max(ax['anchor'],ax['energy'])<=10**6
    return (d,n),(w,v,a,sm['ratio'],ax['ratio'])


def verify(output,*logs):
    assert logs
    proved=set()
    for path in logs:
        pair,(water,small,axis,r1,r2)=record(path)
        assert pair not in proved
        proved.add(pair)
        print('source',path,'pair',*pair,'water',*water,'small',*small,'axis',*axis,'ratios',r1,r2)
    if output!='-':
        with open(output,'x',encoding='utf-8',newline='') as f:
            w=writer(f)
            w.writerow(['d','lo','hi_empty_means_infinity'])
            for d,n in sorted(proved):w.writerow([d,n,n])
    print('PASS fixed integer check',len(proved),sorted(proved))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify(*argv[1:])
