"""Arithmetic checks supporting EFFECTIVE_DIMENSION_ZH.md, using exact fractions.
This is a check of constants and identities, not a proof assistant.
"""
from fractions import Fraction as F
from math import isqrt
from random import Random
from itertools import product

def up(x):
    if x<0:raise ValueError(x)
    d=10**30
    a=isqrt(x.numerator*d*d//x.denominator)
    return F(a+1,d)

def constants(r=10**5):
    N=F(r*r)
    d=r**3
    x=F(1,r)
    e=F(1,2048)
    # A single legal branch gives theta <= 2/r.
    p=F(45,100)*N
    b0=1-2*x
    assert p-1>=2 and p<=N/2 and 2*p<=d
    assert (p*p/d+p/N+up(p*(1+p/N**2)))/(p-2)<2*x*(1-F(2,N))
    assert F(1,2)*up(F(1,2))+5*x<1
    kap=1-4*x-F(2,N)
    assert kap>F('.99995')
    tmax=4*x
    g=F('2.001')*x
    assert 2*x/(1-2*tmax)<g
    assert 1/(1-2*tmax)**2<F('1.0002')
    assert 1/(1-2*tmax)**3<F('1.0003')
    assert e/tmax>=4
    # A small high group. Match all three-output defects together.
    th=2*x/(1-4*x**3)
    R=th/(1-th)
    assert R<F('2.01')*x
    assert 8/(1-e)/(1-4*x**3)**2/(1-th)**2<F('8.01')
    deficit=up(e)+e
    assert deficit/(1-R)<F('.023')
    assert 48*R+37*R**2+4*F('8.01')*F('.023')<(1-8*R)**2
    print('PASS branch, splitting and small high group')
    # Geometric maximum and the energy fraction.
    assert (1+2*tmax+2*tmax)/3<F('.3334')
    ratio=(1-F('.3334'))**2/F('.3334')-1
    assert kap**2*ratio>F('.332')
    assert F('1.0002')**2/F('.332')<F('3.02')
    assert F('3.02')/F('4.02')<F('.752')
    assert (1+g)/(1-g)**4*(1+F(2,N))**2<F('1.001')
    assert F('.752')*F('1.001')*(1+32/(e*N))<F('.754')
    assert (g+F(2,N))/(1-g)<F('2.01')*x
    assert (2*x*x+g*g)/(1-g)**2<7*x*x
    assert (1+g)*4<F('4.01')
    assert 2*g*up(2*N)/(1-g)**2<6
    assert 2*(F(2*N,32)+2)*7/N<1
    assert 2*(F(2*N,32)+2)<N
    print('PASS energy and sparse activation')
    # P >= N/32, V < 40000.
    Pmin=F(N,32)
    assert F(40000,1)/(e*Pmin)<F('.263')
    assert b0-F('.263')>F('.736')
    assert F('8.01')*F('.06')/F('.94')**2<F('.736')
    assert 4*F('.16')/(1-2*F('.16'))<F('.997')<b0-40000/(F('.06')*Pmin)
    minC=F('.16')*F('.06')*N
    assert 40000/minC<F('.00042')
    assert (b0-F('.00042'))*minC>9000**2
    assert 1+up(F('3.02')*F('.00042'))<F('1.036')
    assert F('1.036')/(kap*(1-F('.3334')))<F('1.556')
    assert F('1.001')*F('1.0002')**2*F('1.556')/(2*kap)<F('.785')
    assert F(1,18000)<F('.001')
    assert F('1.0003')*4*4*F(1,8)*F('1.001')**2<3
    assert F('1.001')*F('.752')*F('.00042')<F('.018')**2
    print('PASS small variance geometry')
    # Exceptional group. The same cut is used for every V.
    cut=F('.006')
    mi=22000
    assert F('.785')/cut**2<mi
    lim=2*mi+2
    row=F('4.01')*x+F(mi*7,N)
    assert type(row)==F
    assert row<F('.00006') and 1/(1-row)<F('1.001')
    assert F('1.001')*(mi+lim)*7/N<F('.00005')
    assert (1+200/(Pmin*cut))**2/(1-row)<F('1.001')
    assert F('1.001')*F('.785')<F('.786')
    assert (mi+lim)*F('2.01')*x/(1-row)<F('1.34')
    assert up(mi/(1-row))*F('2.01')*x<F('.0031')
    assert F(1,4)-3*x*x>F('.2499')
    assert 3*x*x/(1-F('.786'))<16*x*x
    assert F('.46')*F('.54')+4*x<F('.2499')
    assert F(1,2)/F('.46')-1<F('.1')
    assert F('.46')*F('.54')-F('.08')**2/F('.4')>F('.2')
    assert F('1.1')*F('.786')<F('.999')
    assert F('.04')*F('.214')/F('.29')>F('.17')**2
    assert F('.785')*(1+3*x*x/F('.04'))<F('.786')
    print('PASS conditional projection and integer variance')
    # Layer normalization. Bounds are deliberately rounded out.
    delta=F('.00005')
    P0=Pmin-mi
    assert P0>F('.9999')*Pmin
    assert 2*delta*N+up(F('1.001')*2*N)+lim+1<e*N/2
    assert F('1.001')*(1+F(mi)/P0)<F('1.002')
    layer_error=delta+up(F('1.002')/P0)+1/P0
    assert layer_error<F('.0002')
    assert (1+delta)*(1+layer_error)/(1-layer_error)<F('1.001')
    assert 2*F('1.001')*F('4.01')*x/P0<F('1e-11')
    assert (1+F(2,N))/(1-(F('2.01')*x)**2)<F('1.0001')
    assert ((1+delta)**2+F(40000)/P0**2)/(1-delta)<F('1.001')
    assert F('1.001')*F('1.34')+delta*F('1.34')+F('1.34')*40000/(P0**2*(1-delta))<F('1.35')
    assert 1+40000/(P0*(1-delta))**2<F('1.001')
    assert F('.0031')+F('1.34')*200/(P0*(1-delta))<F('.0032')
    assert F('1.35')+F('1.001')*F('.0032')/F('.17')<F('1.37')
    sup=F('1.0001')*(F('1.001')*(cut+up(F(mi))/P0)/F('.17')+F('1.37')*F('4.02')*x)
    assert sup<F('.038'),float(sup)
    assert F('1.0001')*(F('1.001')*up(F('.786'))+F('1.37')*F('.018'))<F('.915')
    assert F('1.0001')*F('1.001')*6/199<F('.031')
    assert F('1.001')**4*F('.754')<F('.76')
    assert F('.915')**2+F('.018')**2<F('.84')
    print('PASS centered conditional errors and layer normalization')
    # Fixed k decomposition.
    assert F('.038')/(1-3*F('1e-11'))<F('.039')
    assert (1+(F('2.01')*x)**2)/(1-(F('2.01')*x)**2)*F('4.01')<F('4.02')
    assert F('4.02')*x/P0<(F('2.01')*x)**2
    assert F('.84')*F('1.001')<F('.842')
    assert (F('4.02')*x/(1-F('2.01')**2*x*x))**2+F('.039')**2<F('.0018')*F('.961')**2
    R2=F('.0018')
    L=1-F(1,500)
    A=1/(1-R2)/L
    B=A/L
    D=4*A*R2
    v=F(48,11)*(4*B*R2+D*D)/(1-D)**2
    om=(B+4*A*A*R2)/(1-D)/(1-v)
    assert D<1 and v<1 and om<F('1.055')
    assert F('1.039')*F('4.01')*x*F('1.001')/(1-3*F('2.01')**2*x*x)<F('4.2')*x
    assert F('1.0002')*(1+F('2.01')**2*x*x)/(1-3*F('2.01')**2*x*x)/(1-(F('2.01')*x)**2)**2<F('1.001')
    assert F('1.001')*F('.842')/F('.961')<F('.878')
    assert F('1.055')*F('.878')+501*F('4.2')*x<1
    print('PASS clique criterion, final ratio <',float(F('1.055')*F('.878')+501*F('4.2')*x))


def solve(M,y):
    rows=[a[:]+[b] for a,b in zip(M,y)]
    for i in range(len(y)):
        s=rows[i][i]
        assert s!=0
        rows[i]=[z/s for z in rows[i]]
        for j in range(len(y)):
            if i!=j:rows[j]=[a-rows[j][i]*b for a,b in zip(rows[j],rows[i])]
    return [row[-1] for row in rows]


def identities():
    rng=Random(729014)
    moments=branches=0
    for n in (7,11,18,23):
        for count in (1,2):
            for trial in range(8):
                p=[F(rng.randrange(3,18),100) for _ in range(n)]
                a=[v*F(rng.randrange(-12,16),100) for v in p]
                lam=1-F(1,2*n)
                P=sum(p)
                W=lambda i,j:lam*(p[i]*p[j]-a[i]*a[j]) if i!=j else p[i]
                V=sum(W(i,j) for i in range(n) for j in range(n))-P*P
                e=[sum(W(i,j) for j in range(n))/p[i]-P-V/P for i in range(n)]
                I=range(count);J=range(count,n)
                P0=sum(p[i] for i in J)
                avg=lambda v:sum(p[i]*v[i] for i in J)/P0
                M=[[W(i,j)-p[i]*p[j] for j in I] for i in I]
                laws=( {(0,):1-p[0],(1,):p[0]} if count==1 else
                       {(0,0):1-p[0]-p[1]+W(0,1),(0,1):p[1]-W(0,1),
                        (1,0):p[0]-W(0,1),(1,1):W(0,1)} )
                assert min(laws.values())>0
                X=[]
                for x,prob in laws.items():
                    b=solve(M,[x[i]-p[i] for i in I])
                    score=sum(a[i]*b[i] for i in I)
                    q={i:p[i]+sum((W(i,j)-p[i]*p[j])*b[j] for j in I) for i in J}
                    Px=sum(q.values())
                    X.append((prob,score,q,Px,Px+sum(x)-P))
                Vp=V-sum(pr*R*R for pr,l,q,U,R in X)
                assert Vp>0
                T=sum(W(i,j) for i in J for j in J if i!=j)
                X=[(pr,l,q,U,R,Vp*(1+R/8)) for pr,l,q,U,R in X]
                assert sum(pr*(U*U-U+v) for pr,l,q,U,R,v in X)==T
                score1=sum(pr*(R+v/U)*l for pr,l,q,U,R,v in X)
                score2=sum(pr*(U-1+v/U)*l for pr,l,q,U,R,v in X)
                for i in J:
                    rho=a[i]/p[i]-sum(a[j] for j in J)/P0
                    Tw=sum(pr*(U-1+v/U)*q[i] for pr,l,q,U,R,v in X)
                    Di=sum(W(i,j) for j in J if i!=j)
                    assert (Di-Tw)/p[i]==e[i]-avg(e)+lam*rho*score1
                    moments+=1
                    for pr,l,q,U,R,v in X:
                        assert q[i]/p[i]-U/P0==-lam*rho*l
                        assert (T*q[i]/U-Tw)/p[i]==-lam*rho*(T*l/U-score2)
                        branches+=1
    print('PASS centered regression rows',moments,'state identities',branches)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use normal Python')
    constants()
    identities()
