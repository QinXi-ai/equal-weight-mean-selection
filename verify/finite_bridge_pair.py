"""Exact two-prototype conditional laws and independent moment recovery."""
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
import sys
from finite_bridge_single import (I,coefficients,vec,convert,integer,inner,zero,
    shape,rankcap,recover,axis,rank,parameters,geometry,check_boxes)
from finite_bridge_single_guard import lift
from finite_bridge_slide import contact
from finite_bridge_regression import verify
from finite_bridge_regression_audit import polynomial


def scales(t,u,z):
    assert 0<t<u<z<F(1,2)
    s=min(z,t*u/(2*t-u)) if u<2*t else z
    A=lift(t,u)
    B=lift(s,z) if s<z else F(1)
    assert A>=1 and B>=1
    # Mark probabilities on [u,z] are
    # x*(z-x)*a/(1-2*x) and x*(x-u)*b/(1-2*x).
    a=(1-2*u)/(A*u*(z-u))
    b=(1-2*z)/(B*z*(z-u))
    # Check 1 - p_A - p_B directly as a quadratic.
    r=a-b
    q=b*u-a*z-2
    tests=[u,z]
    if r>0 and u<-q/(2*r)<z:tests.append(-q/(2*r))
    assert all(1+y*(q+r*y)>=0 for y in tests)
    return A,B


@lru_cache(maxsize=256)
def basis(rec,M,t,u,z):
    A,B=scales(t,u,z)
    X,U,V,a,b,p,v,G,w=coefficients(contact(rec,t),M,u)
    P=(U[0]+z*U[1])*z*B/(1-2*z)
    W=(V[0]+z*V[1])*z*B/(1-2*z)
    assert 0<P<1
    return X,U,V,(I(1),I(0)),(a,I(0),b),((p,v),(P,W))


def next_law(h,B,V,k,js):
    p=h[0]*V[0]+h[1]*V[1]
    G=(B[0]*V[0]+B[1]*V[1],B[1]*V[0]+B[2]*V[1])
    D=p*(1-p)-(k-1)*(G[0]*V[0]+G[1]*V[1])
    assert k>=1 and 0<p<1 and D>0
    mean,var=k*p,k*D
    assert js==sorted(set(js)) and 0<=js[0]<=js[-1]<=k
    if k==1:
        assert js==[0,1]
        prob=[1-p,p]
    else:
        assert len(js)==3
        prob=[]
        for j in js:
            a,c=(i for i in js if i!=j)
            w=((mean-a)*(mean-c)+var)/((j-a)*(j-c))
            assert w>0
            prob.append(w)
    zero(sum(prob)-1)
    zero(sum(w*j for w,j in zip(prob,js))-mean)
    zero(sum(w*(j-mean)**2 for w,j in zip(prob,js))-var)
    mat=tuple(x+k*G[i]*G[j]/D for x,(i,j) in zip(B,((0,0),(0,1),(1,1))))
    return [(w,vec(1,h,(mean-j)/D,G),mat) for w,j in zip(prob,js)]


def branches(X,U,V,h,B,T,L,theta,rho=F(0),ratio=F(1),tilt=F(0)):
    assert 2<=L<T and abs(theta)<1 and abs(rho)<1 and ratio>0
    delta=F(T*(L-1),L*(T-1))
    r,s,b=((x-(1-delta)*h[i]*h[j])/delta for x,(i,j) in
           zip(B,((0,0),(0,1),(1,1))))
    assert b>0 and s*s/b>r
    size=F(T,L)
    norm=size/I(1-theta*theta).sqrt()
    Y=vec(size*h[0],U,size*h[1],V)
    W=vec(norm*s/b.sqrt(),U,norm*b.sqrt(),V)
    Z=vec(norm*(s*s/b-r).sqrt(),U,0,V)
    C=vec(1,W,-theta,Z)
    Q=vec(1,Z,-theta,W)
    if rho or ratio!=1 or tilt:
        co=(1-tilt*tilt)/(1+tilt*tilt)
        si=2*tilt/(1+tilt*tilt)
        Q=tuple(x/I(1-rho*rho).sqrt() for x in Q)
        return [(*convert(X,vec(1,Y,v,Q)),
                 *convert(X,vec(co+v*si,C,rho*(v*co-si),Q))[-2:]) for v in (ratio,-1/ratio)]
    return [(*convert(X,vec(1,Y,v,Q)),*convert(X,C)[-2:]) for v in (1,-1)]


def suggest(obj,t):
    import numpy as np
    Y,C=recover(obj)
    y=np.linspace(1.e-8,float(t),4097)
    p=(float(Y[0])+float(Y[1])*y)*y/(1-2*y)
    c=(float(C[0])+float(C[1])*y)*y/(1-2*y)
    return rankcap(p,c,0,1)


def entry(rec,M,t,u,z,counts,block,stats=None,create=False):
    d,n=rec[:2]
    X,U,V,h,B,profiles=basis(rec,M,t,u,z)
    T=M-sum(counts)
    rev,tree=block
    if create:rev=F(rev)
    assert rev in (0,1,2,3)
    order=[i for i in (0,1) if counts[i]]
    if rev:order.reverse()
    samples=[]
    def descend(path,h,B,js,prob,data):
        if path:
            i=path[0]
            supp=[int(v[0]) if create else integer(v[0]) for v in data]
            states=next_law(h,B,profiles[i],counts[i],supp)
            assert all(len(v)==len(data[0]) and len(v) in (2,3,5) for v in data)
            slope=F(0)
            adjust=()
            if len(data[0])>=3:
                assert len(path)==1 and all(v[2:]==data[0][2:] for v in data)
                slope=F(str(data[0][2])) if create else data[0][2]
                if len(data[0])==5:
                    adjust=tuple(F(str(x)) for x in data[0][3:]) if create else data[0][3:]
                if stats is not None:
                    stats['matrix shifts' if adjust else 'variable scales']+=1
            avg=sum(w*j for j,(w,_,_) in zip(supp,states))
            factors=[1+slope*(j-avg) for j in supp]
            assert all(x>0 for x in factors)
            zero(sum(x*w for x,(w,_,_) in zip(factors,states))-1)
            parts=[]
            for datum,(p,hh,BB),factor in zip(data,states,factors,strict=True):
                j,child=datum[:2]
                if slope:BB=tuple(x*factor for x in BB)
                if adjust:BB=tuple(x+(j-avg)*r for x,r in zip(BB,(0,*adjust)))
                chosen=list(js)
                chosen[i]=int(j)
                part=descend(path[1:],hh,BB,tuple(chosen),prob*p,child)
                parts.append((F(j),part,slope,*adjust) if slope or adjust else (F(j),part))
            return tuple(parts)
        if create:
            L,turn,*extra=data
            theta=F(round(turn*1.e8),10**8)
            extra=[F(round(v*1.e8),10**8) for v in extra]
        else:
            L,theta,R,S,*extra=data
            L=integer(L)
        assert L+sum(js)<=n and len(extra) in (0,3)
        curves=branches(X,U,V,h,B,T,L,theta,*extra)
        ratio=extra[1] if extra else F(1)
        p=1/(1+ratio*ratio)
        if create:R,S=(suggest(obj,t) for obj in curves)
        if extra and stats is not None:stats['rotated leaves']+=1
        for obj,cap,chance in zip(curves,(R,S),(p,1-p),strict=True):
            if stats is None:
                assert shape(obj,L,t,cap)
            else:
                assert 0<cap<F(1,L)
                rank(axis(obj,t),cap,max(F(1,2),(L-1)*cap))
                samples.append((prob*chance,js,L,*recover(obj)))
                stats['curves']+=1
        return (F(L),theta,R,S,*extra)
    if rev in (2,3):
        from finite_bridge_joint_pair import regression,inverse
        shift,B2,rhs,column=regression(h,B,profiles,counts)
        assert all(len(row)==(4 if rev==3 else 3) for row in tree)
        pairs=[(int(j),int(k)) if create else (integer(j),integer(k)) for j,k,*_ in tree]
        scales_j=[F(str(v[2])) if create else v[2] for v in tree] if rev==3 else [F(1)]*len(tree)
        assert all(x>0 for x in scales_j)
        if rev==3:rhs.append(1)
        assert len(pairs)==len(rhs) and all(0<=j<=counts[0] and 0<=k<=counts[1] for j,k in pairs)
        columns=[column(*js) for js in pairs]
        if rev==3:
            for col,x in zip(columns,scales_j):col.append(x)
        ws=[sum((a*x for a,x in zip(row,rhs)),I(0)) for row in inverse(columns)]
        assert all(w>0 for w in ws)
        for i,v in enumerate(rhs):zero(sum(w*row[i] for w,row in zip(ws,columns))-v)
        ans=[]
        for (j,k),p,part,x in zip(pairs,ws,tree,scales_j,strict=True):
            child=descend([],shift(j,k),tuple(b*x for b in B2),(j,k),p,part[-1])
            ans.append((F(j),F(k),x,child) if rev==3 else (F(j),F(k),child))
        ans=tuple(ans)
        if stats is not None:
            stats['simultaneous']+=1
            if rev==3:stats['joint scales']+=1
    else:ans=descend(order,h,B,(0,0),I(1),tree)
    if stats is not None:
        moments(rec,M,t,u,z,counts,samples)
        stats['type_counts']+=1
    return rev,ans


def moments(rec,M,t,u,z,counts,samples):
    d,n=rec[:2]
    T=M-sum(counts)
    X=basis(rec,M,t,u,z)[0]
    b=X/d
    alpha=1+b/n
    mu=(b,-alpha)
    ident=(1,-2)
    A=F(M,d)
    B=F(M*(M-1),d*(d-1))
    high=[(l*y,l*y*(b-alpha*y)/(1-2*y)) for l,y in zip(scales(t,u,z),(u,z))]
    zero(sum(p for p,js,L,Y,C in samples)-1)
    for i,k in enumerate(counts):
        if not k:continue
        x,a=high[i]
        zero(A*sum(p*js[i] for p,js,L,Y,C in samples)/k-a)
        for j,q in enumerate(counts):
            if q<=int(i==j):continue
            y,c=high[j]
            total=sum(p*js[i]*(js[j]-int(i==j)) for p,js,L,Y,C in samples)
            zero(B*total/(k*(q-int(i==j)))-(x*c+y*a-alpha*x*y))
        for j in range(2):
            total=sum(p*js[i]*L*Y[j] for p,js,L,Y,C in samples)
            zero(B*total/(k*T)-(x*mu[j]+(a-alpha*x)*ident[j]))
    for i in range(2):
        zero(A*sum(p*L*Y[i] for p,js,L,Y,C in samples)/T-mu[i])
        for j in range(2):
            total=sum(p*L*(L-1)*(Y[i]*Y[j]-C[i]*C[j]) for p,js,L,Y,C in samples)
            wanted=ident[i]*mu[j]+ident[j]*mu[i]-alpha*ident[i]*ident[j]
            zero(B*total/(T*(T-1))-wanted)


def base_case(rec,t,M,ext,stats=None):
    d,n,h,H,m,t0,tool=rec
    assert 3<=H and H in (h-1,h) and h<m<=n<M<d
    if not ext:
        assert t<=t0 and inner(*rec)
    elif len(ext)==3:
        from finite_bridge_nested import verify as nested
        nested(rec,M,t,ext,stats)
    else:
        assert t0<t<=ext[0]
        verify(rec,ext)
        if stats is not None:polynomial(parameters(*rec[:5]),rec,ext,stats)


def second_cap(blocks):
    cap=max(k-a for k,row in enumerate(blocks,1) for a,block in enumerate(row) if block)
    assert 1<=cap<=len(blocks)
    for k,row in enumerate(blocks,1):
        assert all(bool(b)==(k-a<=cap) for a,b in enumerate(row))
    return cap


def check(rec,proof,stats=None,subcap=None):
    t,u,z,m,ext,blocks=proof
    M=integer(m)
    assert 1<=len(blocks)<=M-3
    scales(t,u,z)
    base_case(rec,t,M,ext,stats)
    for k,row in enumerate(blocks,1):
        assert len(row)==k+1
        for a,block in enumerate(row):
            if subcap is not None and k-a>subcap:
                assert not block
                if stats is not None:stats['excluded by type']+=1
                continue
            entry(rec,M,t,u,z,(a,k-a),block,stats)


def extension(rec,t,M):
    from finite_bridge_nested import search as nested
    from finite_bridge_regression import candidates,materialize
    if t<=rec[5]:return ()
    ext=nested(rec,M,t)
    if ext:return ext
    if rec[0]<=68:
        ext=nested(rec,M,t,flexible=True)
        if ext:return ext
        if rec[0] in (64,68):
            ext=nested(rec,M,t,flexible=True,hard=True)
            if ext:return ext
    for row in candidates(rec,20):
        if row[0]<t:continue
        ext=materialize(rec,row)
        if ext:return ext
    return nested(rec,M,t,flexible=True) if rec[0]>68 else None


def attempt(rec,M,t,u,z,K,joint=True,lp=False,verbose=False,refined=True,subcap=None):
    from finite_bridge_pair_scan import mixed
    work=contact(rec,t)
    def geo(K):
        return geometry(work,M,z,K,joint,None if lp else {},refined=refined,second=u,subcap=subcap)
    mode,atoms,fail,used,why=geo(K)
    if mode!='exchange':return None,('geometry',fail,why)
    if verbose:print('geom',K,len(atoms),flush=True)
    proposal=tuple(mixed(rec,float(z),float(t),float(u),M-rec[1],K,
                         simultaneous=True,flexible=True,subcap=subcap))
    if not proposal:return None,('empty',)
    if len(proposal)<K:
        mode,atoms,fail,used,why=geo(len(proposal))
        if mode!='exchange':return None,('short',len(proposal),fail,why)
    if verbose:print('levels',len(proposal),flush=True)
    ext=extension(rec,t,M)
    if ext is None:return None,('extension',)
    if verbose:print('extension',len(ext),flush=True)
    blocks=[]
    for k,row in enumerate(proposal,1):
        full=[]
        for a,block in enumerate(row):
            if subcap is not None and k-a>subcap:
                assert not block
                full.append(())
                continue
            try:full.append(entry(rec,M,t,u,z,(a,k-a),block,create=True))
            except AssertionError:return None,('continuous',k,a)
        blocks.append(tuple(full))
        if verbose:print('exact',k,flush=True)
    proof=t,u,z,F(M),ext,tuple(blocks)
    stats=Counter()
    check(rec,proof,stats,subcap)
    return (proof,atoms),('PASS',len(blocks),len(atoms),dict(stats))


if __name__=='__main__':
    from finite_bridge_slide import hints
    from finite_bridge_single_scan import source
    if not __debug__:raise RuntimeError('Use assertions')
    for x in sys.argv[1:]:
        d,n,add,delta,gap,K=map(int,x.split(','))
        rec=source(d,n)
        z=hints()[d,n]
        t=rec[5]+F(delta,1000)
        u=t+F(gap,1000)
        res,info=attempt(rec,n+add,t,u,z,K,verbose=True)
        print(d,n,info,flush=True)
