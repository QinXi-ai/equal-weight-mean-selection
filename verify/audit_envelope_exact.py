"""Finite polynomial identities and additional tests for envelope_exact.py.

No approximation is used. The optional grid is a regression test. The
degree bounds and sign proof in ENVELOPE_EXACT_ZH.md are independent of it.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, isqrt
from envelope_exact import (branch, coefficients, compare, enclosure,
                            evaluate, onset, sign, slopes, solve)


def poly(d,n,p):
    return n*(p-1), p*(d-2*p+1-2*n*(d-p)), n*p*(d-p)*(d-p+1)


def identities():
    # Identity degrees at most (4,4,8), allowing zero leading coefficients.
    for d,n,p in product(range(5),range(5),range(9)):
        a,b,c=poly(d,n,p)
        A,B,C=poly(d,n,p+1)
        resultant=(a*C-A*c)**2-(a*B-A*b)*(b*C-B*c)
        assert resultant==n*n*(d-p)*evaluate(coefficients(d,n),p)
        x=d+1-n
        y=(p-n)*((x-p)**2-(n-1)*p*(n-p))
        assert (a*x+b)*x+c==y
        x=d-p
        assert (a*x+b)*x+c==x*(n*(2*p-d)+p*(d-2*p+1))
    print('PASS resultant and branch identities, 5 x 5 x 9')


def interpolate(values):
    # Forward differences in the falling factorial basis, then expand.
    v=list(values)
    basis=[1]
    coeff=[Q()] * len(v)
    while v:
        for i,a in enumerate(basis):coeff[i]+=a*v[0]
        k=len(basis)-1
        basis=[t-k*s for t,s in zip([0]+basis,basis+[0])]
        v=[Q(y-x,k+1) for x,y in zip(v,v[1:])]
    return coeff


def expansion(large,u,v):
    if large:d,n,P=3*(u+2)+v,u+3,u+2
    else:d,n,P=3*(u+4),u+v+5,u+4
    raw=coefficients(d,n)
    return [sum(raw[j]*comb(j,l)*comb(5-j,i-l)*P**l
                for j in range(6) for l in range(min(j,i)+1))
            for i in range(6)]


def desc():
    for large,spec in ((True,'+++??+'),(False,'++?---')):
        samples=[[expansion(large,u,v) for u in range(7)] for v in range(7)]
        for i,c in enumerate(spec):
            temp=[interpolate([row[i] for row in vs]) for vs in samples]
            cs=[interpolate(q) for q in zip(*temp)]
            terms={(j,k):v for j,col in enumerate(cs) for k,v in enumerate(col) if v}
            assert max(j+k for j,k in terms)<=6
            assert all(q.denominator==1 for q in terms.values())
            if c!='?':
                assert all((q>0)==(c=='+') for q in terms.values())
                if i<5:assert (0,0) in terms
                else:assert (0,1) in terms and all(k>0 for j,k in terms)
            print('coefficient',int(large),i,c,'positive',sum(q>0 for q in terms.values()),
                  'negative',sum(q<0 for q in terms.values()),'constant',terms.get((0,0),0))
    for d,expect in [(9,(0,-1104,-186)),(10,(360,-1440,-288)),(11,(1136,-1616,-376))]:
        for j in range(3):
            assert evaluate(coefficients(d,j+4),3)==evaluate(expect,j)
    assert evaluate(coefficients(9,4),2)>0
    print('PASS transformed signs and small-d cases')


def independent(d,n,p):
    # Recompute the smaller root by completing the square, scaled to dnE.
    if n==1:return d,0,1
    a,b,c=poly(d,n,p)
    if not a:return d*n,0,2*n-1
    q=b*b-4*a*c
    t=isqrt(q)
    if t*t==q:return -b-t,0,2*a
    return -b,q,2*a


def common_root(d,n,i,root):
    a,q,c=root
    aa,bb,cc=poly(d,n,i)
    # q is zero or a nonsquare. In both cases also test the side of
    # the vertex, so agreement with a larger root cannot pass.
    assert aa*(a*a+q)+bb*a*c+cc*c*c==0,(d,n,i,root)
    assert q==0 or 2*aa*a+bb*c==0
    assert 2*aa*a+bb*c<=0 and (q!=0 or 2*aa*a+bb*c<0)


def grid(maxd,maxn):
    count=Counter()
    for n in range(2,maxn+1):
        if n>=3:
            T,p=onset(n)
            assert T==max(n+i+isqrt((n-1)*i*(n-i)-1) for i in range(2,n))
            assert solve(T-1,n).winners!= (n,)
            assert n in solve(T,n).winners and solve(T+1,n).winners==(n,)
        for d in range(4,maxd+1):
            P=min(n,d//2)
            roots=[independent(d,n,p) for p in range(1,P+1)]
            # Enclose each radical by exact integer square roots at a scale
            # much smaller than the gaps in this test. Prove any putative
            # equality by substitution in the other branch polynomial.
            scaled=[]
            for i,(a,q,c) in enumerate(roots,1):
                top=(a<<128)-isqrt(q<<256)
                v=top//c
                scaled.append(v)
                if i>1 and abs(v-scaled[-2])<3:
                    common_root(d,n,i-1,roots[i-1])
                    assert v==scaled[-2]
            runs=slopes(d,n)
            actual=[sign(b-a) for a,b in zip(scaled,scaled[1:])]
            assert actual==[s for l,h,s in runs for _ in range(l,h+1)],(d,n)
            winner=max(scaled)
            win=tuple(p for p,v in enumerate(scaled,1) if v==winner)
            answer=solve(d,n)
            for p,v in enumerate(scaled,1):
                if winner-v<3:
                    common_root(d,n,p,roots[win[0]-1])
                    assert winner==v
            assert answer.winners==win,(d,n,win)
            assert len(win)<=2 and (len(win)==1 or win[1]-win[0]==1 or win[1]==n)
            for p in win:
                assert compare(branch(d,n,p),answer.value)==0
            low,high=enclosure(answer.value,24)
            assert 0<=low<=high<=low+1
            assert low*(1<<128)*d*n<=(winner+1)*10**24
            assert high*(1<<128)*d*n>=(winner-1)*10**24
            count.update(cells=1,neighbors=P-1,ties=int(len(win)>1))
    print('PASS exact grid',maxd,maxn,dict(count))


def smoke():
    assert solve(1,1).winners==(0,) and solve(7,1).value==(1,0,1)
    assert solve(3,2).winners==(1,) and onset(2)==(3,1)
    for d,n,x,tags in [(9,4,Q(1,6),(3,4)),(40,14,Q(1,20),(7,8)),
                        (6,3,Q(2,9),(2,3)),(26,9,Q(1,13),(6,9))]:
        a=solve(d,n)
        assert a.winners==tags and compare(a.value,(x.numerator,0,x.denominator))==0,(d,n,a)
    for k in (1,2,9,80,200):
        for n in (10**k+1,(10**k+1)**2):
            T,p=onset(n)
            assert n not in solve(T-1,n).winners
            assert n in solve(T,n).winners
            assert solve(T+1,n).winners==(n,)
            if isqrt(n)**2==n:assert solve(T,n).winners==(p,n)
    print('PASS radical ties and large integer thresholds through 401 digits')


if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('Run without -O')
    identities()
    desc()
    smoke()
    if len(sys.argv)>1:grid(*map(int,sys.argv[1:]))
