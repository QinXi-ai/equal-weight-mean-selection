"""Certify arbitrary two-size mixtures on a fixed budget."""
import csv
from fractions import Fraction as F
from math import sqrt
import sys
from finite_bridge_twin import baseline,aggregate,write_rows,load_bands,values
from finite_bridge_pair_rank import precise
from universal_geom_min_guard import Guard as Minimum
from finite_bridge_joint import Guard as Joint
from finite_bridge_atomic_rows import restore, record


HEAD=('d','n','h','cap','m','r','A','V','lo','hi','sign')


def read(path):
    with open(path,encoding='ascii') as f:
        rows=csv.reader(f)
        assert tuple(next(rows))==HEAD
        for d,n,h,z,m,r,A,V,lo,hi,sign in rows:
            yield (int(d),int(n),int(h),F(z),int(m),int(r),F(A),F(V),F(lo),F(hi),int(sign))


def one(rec,proof=None):
    d,n,h,z,m,r,A,V,lo,hi,sign=rec
    assert h<m<=min(d,n) and h<r<=min(d,n) and 0<=lo<hi and sign in (-1,1)
    assert 0<z<F(1,2)
    vv=values(d,n,n,h)
    assert vv is not None
    X,g,p,_=vv
    log=[]
    answer=precise(*rec,log=log)
    if answer is None:return None
    if proof is None or proof[0]=='minimum':
        if Minimum(d,n,X).certify(z)=='exchange':
            return 'minimum',[],answer
        if proof is not None:return None
    if proof is not None:assert proof[0]=='joint'
    guard=Joint(d,n,X,replay=proof[1] if proof is not None else None)
    if guard.certify(z)!='exchange':return None
    if proof is not None:assert set(proof[1])=={q[:4] for q in guard.atoms}
    return 'joint',guard.atoms,answer


def direct(rec,obj):
    import mpmath as mp
    mp.mp.dps=70
    def cv(x):return mp.mpf(x.numerator)/x.denominator
    d,n,h,z,m,r,A,V,lo,hi,sign=rec
    j=h-1
    D=d-2*h+1
    X=(h*(2*n*(d-h)-D)-mp.sqrt(h*D*(4*n*(d-h)*(n-h)+h*D)))/(2*n*j)
    b=X/d
    g=1-2*h/(X+h)
    p=(h+h*(d-1)*g/D)/2
    v=p+mp.mpf(j*h)/D
    c=mp.mpf(j*h*(d-1))/D
    def coeff(u,w,M):
        return (j*(M-h)*w*w)/((M-1)*u*u-2*M*j*u+M*j*h)
    A,V=map(cv,(A,V))
    C=coeff(A,V,m)
    f=lambda t:c+t*(c-C)-coeff(p+t*(p-A),v+t*(v-V),r)
    t=mp.findroot(f,(cv(lo),cv(hi)),solver='bisect',maxsteps=260,tol=mp.mpf('1e-60'))
    assert cv(lo)<t<cv(hi) and abs(f(t))<mp.mpf('1e-50')
    w=t/(1+t)
    a=p+t*(p-A)
    v1=v+t*(v-V)
    def pair(M,l,k,x):
        q=l/M
        q1=k/M
        d0=q-mp.mpf(j)/(M-1)
        ww=mp.sqrt(d0*d0+mp.mpf(j*(M-h))/(M*(M-1)**2))
        u=x*(X+h)/h-1
        L=1-u*u/(1-2*x)
        S=1+u-L
        return q*L+q1*S,ww*L+(d0*q1/ww)*S
    mu=lambda x:b*x+(2*b-1-b/n)*x*x/(1-2*x)
    pts=[mp.mpf(0),cv(z)/11,h/(X+h),cv(z)*mp.mpf(7)/8,cv(z)]
    for x in pts:
        y,z1=pair(m,A,V,x)
        yy,z2=pair(r,a,v1,x)
        assert abs(w*m*y+(1-w)*r*yy-d*mu(x))<mp.mpf('1e-48')
        for u in pts:
            q,vq=pair(m,A,V,u)
            qq,vv=pair(r,a,v1,u)
            actual=w*m*(m-1)*(y*q-z1*vq)+(1-w)*r*(r-1)*(yy*qq-z2*vv)
            target=d*(d-1)*(x*mu(u)+u*mu(x)-(1+b/n)*x*u)
            assert abs(actual-target)<mp.mpf('1e-48')


def main(mode,prior,proposals,rows,dual,summary):
    base=baseline(prior)
    data=[]
    seen=set()
    proof=restore(dual) if mode=='check' else None
    assert mode in ('check','search')
    source=read(rows) if mode=='check' else read(proposals)
    for rec in source:
        d,n=rec[:2]
        assert not any(a<=n and (c is None or c>=n) for a,c in base.get(d,()))
        if mode=='search' and (d,n) in seen:continue
        assert (d,n) not in seen
        obj=one(rec,proof.pop((d,n)) if proof is not None else None)
        if obj is None:
            assert mode=='search'
            print('gap',d,n,rec[3],flush=True)
            continue
        if mode=='check':direct(rec,obj[2])
        seen.add((d,n))
        data.append((rec,*obj[:2]))
        print('success',d,n,rec[3],obj[0],len(obj[1]),flush=True)
    ranges=aggregate([(d,n,n) for d,n in sorted(seen)],base)
    if mode=='check':
        assert not proof and ranges==load_bands(summary)
        print('PASS two-size mixtures',len(data),'moments',25*len(data),
              'atomic rectangles',sum(len(t[2]) for t in data))
    else:
        write_rows(rows,HEAD,sorted(t[0] for t in data))
        record(dual,data)
        write_rows(summary,('d','lo','hi_empty_means_infinity'),ranges)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    main(*sys.argv[1:])
