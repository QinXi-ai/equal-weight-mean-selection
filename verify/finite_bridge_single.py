"""Exact single-prototype compression certificates. Search is optional."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

from finite_bridge_twin import values
from finite_bridge_strata import parameters,inner
from finite_bridge_regression_rows import paths,read,write,save,baseline,aggregate,load_bands,shapes
from finite_bridge_single_guard import geometry,lift
from finite_bridge_branch import I,shape,rankcap
from finite_bridge_branch_audit import zero,recover,geometry as axis,rank,check_boxes


def integer(q):
    assert q.denominator==1
    return int(q)


def vec(a,X,b,Y):
    return tuple(a*x+b*y for x,y in zip(X,Y))


@lru_cache(maxsize=1024)
def coefficients(rec,M,z):
    d,n,h,H,m,t,tool=rec
    assert n<M<d and m<=n and t<z<F(1,2)
    X=values(d,n,n,h)[0]
    b=X/d
    alpha=1+b/n
    ell=F(d*(M-1),M*(d-1))*alpha
    assert ell>1 and 2*b>alpha
    Y=F(d,M)
    U=(Y*b,-Y*alpha)
    V=(Y*(alpha-b),U[1])
    a,b=1-1/ell,1/ell
    l=lift(t,z)
    assert l>=1
    p=(U[0]+z*U[1])*z*l/(1-2*z)
    v=(V[0]+z*V[1])*z*l/(1-2*z)
    assert p>0 and p<1
    G=(a*p,b*v)
    w=p*G[0]+v*G[1]
    return X,U,V,a,b,p,v,G,w


@lru_cache(maxsize=2048)
def layer(rec,M,z,k):
    X,U,V,a,b,p,v,G,w=coefficients(rec,M,z)
    den=p*(1-p)-(k-1)*w
    assert den>0 and k>=1
    return k*p,k*den,den


def weights(rec,M,z,k,js):
    mean,var,den=layer(rec,M,z,k)
    assert js==sorted(set(js)) and 0<=js[0] and js[-1]<=min(k,rec[1])
    if k==1:
        assert js==[0,1]
        return (1-mean,mean)
    assert len(js)==3
    out=[]
    for j in js:
        u,v=(i for i in js if i!=j)
        p=((mean-u)*(mean-v)+var)/((j-u)*(j-v))
        assert p>0
        out.append(p)
    return tuple(out)


def convert(X,row):
    a,b=row
    y=a/2+b/8
    return (X,I(F(1,2)),None,y,2*y+b/8)


@lru_cache(maxsize=2048)
def curves(rec,M,z,k,j,L,theta,*,beta=F(1),cross=F(0),extra=F(0),
           rho=F(0),ratio=F(1),tilt=F(0)):
    X,U,V,a,b,p,v,G,w=coefficients(rec,M,z)
    mean,var,den=layer(rec,M,z,k)
    T=M-k
    assert 2<=L<T and L+j<=rec[1] and abs(theta)<1
    assert beta>0 and abs(rho)<1 and ratio>0
    ell=F(T*(L-1),L*(T-1))
    shift=(mean-j)/den
    A,B=1+shift*G[0],shift*G[1]
    r=(beta*(a+k*G[0]**2/den)-(1-ell)*A**2)/ell
    s=(beta*k*G[0]*G[1]/den+cross-(1-ell)*A*B)/ell
    t=(beta*(b+k*G[1]**2/den)+extra-(1-ell)*B**2)/ell
    assert t>0 and s**2/t-r>0
    base=F(T,L)
    coef=base/I(1-theta*theta).sqrt()
    Y=vec(base*A,U,base*B,V)
    W=vec(coef*s/t.sqrt(),U,coef*t.sqrt(),V)
    Z=vec(coef*(s**2/t-r).sqrt(),U,0,V)
    hazard=vec(1,W,-theta,Z)
    offset=vec(1,Z,-theta,W)
    if rho or tilt or ratio!=1:
        co,si=(1-tilt*tilt)/(1+tilt*tilt),2*tilt/(1+tilt*tilt)
        offset=tuple(v/I(1-rho*rho).sqrt() for v in offset)
        out=[]
        for xi in (ratio,-1/ratio):
            q=convert(X,vec(co+xi*si,hazard,rho*(xi*co-si),offset))
            out.append((*convert(X,vec(1,Y,xi,offset)),*q[-2:]))
        return tuple(out)
    q=convert(X,hazard)
    return tuple((*convert(X,vec(1,Y,sign,offset)),*q[-2:]) for sign in (1,-1))


def independent(rec,M,z,k,parts,ws):
    # Recover raw target coefficients and mixed exceptional moments before
    # any change of basis, as a check against the full moment calculation.
    d,n,h,H,m,t,tool=rec
    X,U,V,a,b,p,v,G,w=coefficients(rec,M,z)
    coef=X/d
    alpha=1+coef/n
    mu=(coef,-alpha)
    ident=(1,-2)
    L=lift(t,z)
    eta=L*z
    Hmu=eta*(coef-alpha*z)/(1-2*z)
    T=M-k
    js=[integer(part[0]) for part in parts]
    zero(sum(ws)-1)
    zero(F(M,d*k)*sum(q*j for q,j in zip(ws,js))-Hmu)
    if k>1:
        pair=F(M*(M-1),d*(d-1)*k*(k-1))*sum(q*j*(j-1) for q,j in zip(ws,js))
        zero(pair-eta*(2*Hmu-alpha*eta))
    samples=[]
    for part,q in zip(parts,ws):
        j,l,theta,R,S=part[:5]
        j,l=integer(j),integer(l)
        opts=settings(rec,M,z,k,j,parts,part)
        w=1/(1+opts.get('ratio',F(1))**2)
        for obj,bound,chance in zip(curves(rec,M,z,k,j,l,theta,**opts),(R,S),(w,1-w)):
            rank(axis(obj,t),bound,max(F(1,2),(l-1)*bound))
            Y,C=recover(obj)
            samples.append((q*chance,j,l,Y,C))
    for i in range(2):
        zero(F(M,d*T)*sum(q*l*Y[i] for q,j,l,Y,C in samples)-mu[i])
        cross=F(M*(M-1),d*(d-1)*T*k)*sum(q*j*l*Y[i] for q,j,l,Y,C in samples)
        zero(cross-eta*mu[i]-(Hmu-alpha*eta)*ident[i])
        for r in range(2):
            raw=sum(q*l*(l-1)*(Y[i]*Y[r]-C[i]*C[r]) for q,j,l,Y,C in samples)
            target=ident[i]*mu[r]+ident[r]*mu[i]-alpha*ident[i]*ident[r]
            zero(F(M*(M-1),d*(d-1)*T*(T-1))*raw-target)


def scale(rec,M,z,k,j,parts):
    if len(parts[0])==5:
        assert all(len(v)==5 for v in parts)
        return F(1)
    assert all(len(v) in (6,8,11) and v[5:8]==parts[0][5:8] for v in parts)
    mean=layer(rec,M,z,k)[0]
    beta=1+parts[0][5]*(j-mean)
    assert beta>0
    return beta


def settings(rec,M,z,k,j,parts,part):
    opts=dict(beta=scale(rec,M,z,k,j,parts))
    if len(part)>=8:
        r=j-layer(rec,M,z,k)[0]
        opts.update(cross=r*part[6],extra=r*part[7])
    if len(part)==11:
        opts.update(rho=part[8],ratio=part[9],tilt=part[10])
    return opts


def check(rec,cert,stats=None):
    assert inner(*rec)
    conditioned(rec,cert,stats)


def conditioned(rec,cert,stats=None):
    # The caller supplies a separate certificate on [0,t] for k=0.
    d,n,h,H,m,t,tool=rec
    z,M,blocks=cert
    M=integer(M)
    assert 3<=H and H in (h,h-1) and h<m<=n<M<d
    assert 1<=len(blocks)<=min(M-2,n-1)
    for k,parts in enumerate(blocks,1):
        ws=weights(rec,M,z,k,[integer(v[0]) for v in parts])
        if stats is not None:
            independent(rec,M,z,k,parts,ws)
            stats['high_counts']+=1
            stats['conditional_counts']+=len(parts)
            if len(parts[0])==6:stats['variable scales']+=1
            if len(parts[0])>=8:stats['matrix shifts']+=1
            stats['rotated leaves']+=sum(len(p)==11 for p in parts)
            continue
        for v in parts:
            j,L,theta,R,S=v[:5]
            j,L=integer(j),integer(L)
            opts=settings(rec,M,z,k,j,parts,v)
            for obj,cap in zip(curves(rec,M,z,k,j,L,theta,**opts),(R,S)):
                assert shape(obj,L,t,cap),(d,n,k,j,L,cap)


def produce(rec,M,z,upto,flexible=False,hard=False):
    import numpy as np
    from finite_bridge_single_scan import support,params
    d,n,h,H,m,t,tool=rec
    info=params(rec,float(z),M-n)
    if not info:return
    grid=np.linspace(1.e-9,float(t),4097)
    for k in range(1,upto+1):
        parts=support(info,k)
        slope=F(0)
        matrix=()
        twists={}
        if not parts and flexible:
            proposed=flexparts(info,k,float(z),hard)
            if proposed:
                if len(proposed[0])>=3:slope=F(str(proposed[0][2]))
                if len(proposed[0])==5:matrix=tuple(F(str(x)) for x in proposed[0][3:])
                twists={v[0]:tuple(F(round(x*1.e8),10**8) for x in v[1][2:]) for v in proposed}
                parts=[(v[0],*v[1][:2],0) for v in proposed]
        if not parts:return
        row=[]
        for j,L,turn,margin in parts:
            theta=F(round(turn*1.e8),10**8)
            caps=[]
            try:
                tail=(slope,*matrix,*twists.get(j,())) if slope or matrix else ()
                datum=(F(j),F(L),theta,0,0,*tail)
                opts=settings(rec,M,z,k,j,[datum],datum)
                for obj in curves(rec,M,z,k,j,L,theta,**opts):
                    Y,C=recover(obj)
                    p=(float(Y[0])+grid*float(Y[1]))*grid/(1-2*grid)
                    c=(float(C[0])+grid*float(C[1]))*grid/(1-2*grid)
                    R=rankcap(p,c,0,1)
                    if not shape(obj,L,t,R):return
                    caps.append(R)
            except AssertionError:return
            row.append((F(j),F(L),theta,*caps,*tail))
        weights(rec,M,z,k,[int(r[0]) for r in row])
        yield tuple(row)


def flexparts(info,k,z,hard=False):
    import numpy as np
    from finite_bridge_pair_scan import solve_rec
    m,n,t,S,f,p,c,D=info
    if not 0<p<1:return
    X=f(z)
    X=X*(p/X[0])
    V=f(np.linspace(1.e-7,t,103))
    return solve_rec([(X,k)],np.array([1.,0.]),S@S,V,m-k,n,True,hard)


def attempt(rec,z,add,K,joint=False):
    d,n,h,H,m,t,tool=rec
    M=n+add
    trial=list(produce(rec,M,z,K))
    if not trial:return None,'no levels'
    mode,atoms,fail,used,why=geometry(rec,M,z,len(trial),joint)
    report=(add,len(trial),mode,len(atoms),used,fail,why)
    if mode!='exchange':return None,report
    cert=(z,F(M),tuple(trial))
    check(rec,cert)
    check(rec,cert,Counter())
    return (cert,atoms),report


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    from finite_bridge_pad_scan import source
    for item in sys.argv[1:]:
        d,n,z,add,K=item.split(',')
        rec=source(int(d),int(n))
        result,report=attempt(rec,F(z),int(add),int(K))
        print(d,n,z,report,'PASS' if result else '-',flush=True)
