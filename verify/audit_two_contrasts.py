"""Independent rational checks of the signed precision and linear edge formulas."""
from fractions import Fraction as F
from random import Random
from audit_precision import (bil,diag,eye,had,inverse,main_diag,mul,plus,
                             positive,scale,tr,vec)
from audit_slice_precision import pair,trace,norm2
from audit_contrast import jets
from linear_clique import parameters,osc
from guard_two_contrasts import coef,CASES,verify


def direct(k,x,r):
    # Build the proposed raw edge moments before any centering.
    W = [[a*b*(1+q+w) if i!=j else F(0) for j,(b,w) in enumerate(zip(x,r))]
         for i,(a,q) in enumerate(zip(x,r))]
    W = scale(W,F(k*(k-1),sum(map(sum,W))))
    p = [sum(row)/(k-1) for row in W]
    return p, plus(plus(W,diag(p)),pair(p),-1)


def test_data(P,p,V):
    m = len(p)
    k,x,r,D,L = [P[q] for q in ('k','x','r','D','L')]
    assert sum(D)==k*(1-P['B'])/L
    assert p==P['p'] and trace(V)==P['S'] and not any(map(sum,V))
    U = [k*t for t in x]
    den = [1-u+(1-2*u)*w for u,w in zip(U,r)]
    assert P['Z']==[w/a for w,a in zip(r,den)]
    obj = (k-1)*sum(t*w*w/a for t,w,a in zip(x,r,den))
    assert obj==P['EZ']
    z,y = P['Z'],P['Y']
    J = plus(scale(pair(z),P['A0']),pair(y),-P['B0'])
    V0 = plus(diag(D),pair(D),-1/sum(D))
    assert V==plus(V0,mul(diag(D),J,diag(D)),-1)
    Z = scale(pair(P['R']),P['pos'])
    Y = scale(pair(y),P['neg'])
    prec = plus(Z,Y,-1)
    assert mul(prec,diag(D),J)==plus(prec,J,-1)
    assert mul(V,plus(diag([1/t for t in D]),prec),V)==V
    if obj<1:
        assert P['dz']<=P['A0']*osc(z)**2/(1-obj)+P['dy']
    b = max(P['rho'])
    assert k*P['dy']<=b*b/(1-b)**2
    assert P['EY']<=b*b/(4*(1-b))
    assert all(0<t<1 for t in p)
    assert all(i==j or V[i][j]+p[i]*p[j]>=0 for i in range(m)for j in range(m))
    return Z,Y


def differentiate(P,p,V,Z,Y,rng,case):
    # Z = j z z', Y = j y y'. Work with their Gram matrices throughout.
    m = len(p)
    D,S = P['D'],P['S']
    d = diag(D)
    a,omega,floor = case
    j,jp,j2 = [x*a*15/14 for x in jets(S)]
    assert j==coef(1/S,a)>0
    assert P['dz']<=4*j and P['dy']*max(min(P['k'],m-P['k']),floor)<=4*j*omega
    C0 = plus(d,pair(D),-1/sum(D))
    q = 1/(1+trace(mul(d,Z)))
    V0 = plus(C0,mul(d,Z,d),-q)
    b = 1/(1-trace(mul(V0,Y)))
    assert b>=1 and V==plus(V0,mul(V0,Y,V0),b)
    assert trace(mul(V,Y,d,Z))==b*q*trace(mul(d,Y,d,Z))>=0
    C = mul(diag([1/t for t in D]),plus(d,V,-1),diag([1/t for t in D]))
    G = scale(plus(Z,Y,-1),1/j)
    prec = plus(diag([1/t for t in D]),G,j)
    assert mul(V,prec,V)==V
    s = main_diag(V)
    M = had(V,V)
    positive(M)
    PP = diag([2*y/x-1 for x,y in zip(D,s)])
    assert M==plus(mul(d,PP,d),mul(d,d,had(C,C),d,d))
    for i in range(m):
        Wi = sum(D)-D[i]
        z = Z[i][i]
        Rm = trace(mul(d,Z))-z*D[i]*sum(D)/Wi
        assert 1/s[i]-1/D[i]<=1/Wi+z*(sum(D)/Wi)**2/(1+Rm)
    Mi = inverse(M)
    Q = [[F(rng.randint(-4,4)) for _ in p] for _ in p]
    Q = plus(Q,tr(Q))
    W = plus(Q,diag(vec(Mi,main_diag(mul(V,Q,V)))),-1)
    R = mul(V,W,V)
    assert not any(main_diag(R))
    if trace(mul(R,G))<0:
        R = scale(R,-1)
        W = scale(W,-1)
    for _ in range(2):
        t = [F(rng.randint(-8,8),7) for _ in p]
        v = vec(V,t)
        ds = [(1-2*x)*w for x,w in zip(p,v)]
        delta = sum(ds)
        xx = vec(Mi,[-x-jp*delta*y for x,y in zip(ds,main_diag(mul(V,G,V)))])
        H1 = plus(diag(xx),G,jp*delta)
        V1 = scale(mul(V,H1,V),-1)
        assert main_diag(V1)==ds
        jpp = 2*(j2*delta*delta-jp*norm2(v))
        V2 = plus(scale(mul(V,H1,V,H1,V),2),mul(V,G,V),-jpp)
        zz = vec(Mi,[x+2*y*y for x,y in zip(main_diag(V2),v)])
        V2 = plus(V2,mul(V,diag(zz),V),-1)
        assert main_diag(V2)==[-2*y*y for y in v]
        ortho = plus(plus(mul(prec,V2),mul(H1,V1),2),mul(plus(diag(zz),G,jpp),V))
        assert not any(map(any,mul(plus(eye(m),[[F(-1,m)]*m for _ in p]),ortho)))
        assert bil(W,v)+trace(mul(W,V2))/2==(
            bil(R,t)+trace(mul(R,H1,V,H1))-jpp*trace(mul(R,G))/2)
    return 2


def audit():
    assert __debug__
    rng = Random(46115)
    hits = [0]*len(CASES)
    num = recips = tests = 0
    for m,k in [(9,3),(11,4),(12,4),(13,5),(14,5),(15,6),(16,6),(18,6)]:
        for v in range(4):
            x = [F(rng.randint(95,105),100) for _ in range(m)]
            r = [F(rng.randint(-4,4),100+20*v) for _ in range(m)]
            p,V = direct(k,x,r)
            P = parameters(k,x,r)
            Z,Y = test_data(P,p,V)
            num += 1
            for idx,c in enumerate(CASES):
                hits[idx] += int(c in P['cases'])
            if v==3 and P['cases']:
                tests += differentiate(P,p,V,Z,Y,rng,P['cases'][-1])
                recips += m
    assert min(hits)>0 and tests>=12
    print('PASS direct raw edge to restricted inverse',num,'case hits',hits)
    print('PASS signed reciprocal bounds',recips,'two derivatives and trace tests',tests)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    print('PASS interval boxes',sum(map(verify,CASES)))
    audit()
