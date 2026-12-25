"""Stand-alone rational checks for sorted two-layer laws and block corrections."""
from fractions import Fraction as F
from math import comb
from itertools import combinations, product


def sorted_law(d,n,j,b,w,allow_signed=False):
    p=j+1
    den=d-2*j-1
    S=(d-1)*b/den
    delta=F(j*p,d*den)
    ell=F(j*(d-j),d*(d-1))/b
    high=F(p*(d-p),d*(d-1))/b
    nu=[(j+x)/d for x in w]
    t=[(q+delta)/S for q in nu]
    ok=sum(sorted(t)[:p])>=p*ell and sum(sorted(t)[j:])<=(d-j)*high
    if not allow_signed:assert ok and min(t)>=0 and sum(t)<=n
    mass=F(0)
    mean=[F(0)]*d
    U=[[F(0)]*d for _ in range(d)]
    nonnegative=True
    for k in (j,p):
        for A in combinations(range(d),k):
            if k==p:
                m=sum(w[i]for i in A)/(p*comb(d,p))
            else:
                m=sum(1-w[i]for i in range(d)if i not in A)/((d-j)*comb(d,j))
            nonnegative&=m>=0
            mass+=m
            for i in A:
                mean[i]+=m
                for a in A:U[i][a]+=m
    assert mass==1 and mean==nu and nonnegative==ok
    c=b*j/den
    for i,k in product(range(d),repeat=2):
        if i!=k:assert U[i][k]==F(j,d-1)*(nu[i]+nu[k])-F(j*p,d*(d-1))
        M=U[i][k]-nu[i]*t[k]-nu[k]*t[i]+t[i]*t[k]
        gap=b*(t[i]*(i==k)-t[i]*t[k]/n)-M
        assert gap==(2*S-1-b/n)*t[i]*t[k]-(c+delta)*(t[i]+t[k])+delta
    assert (2*S-1-b/n)*delta-(delta+c)**2==delta*(2*b-1-b/n)-(c-delta)**2
    return int(ok and (min(w)<0 or max(w)>1))


def check_sorted():
    cases=expanded=0
    for d,n,j,b in ((9,4,2,F(2,3)),(12,5,3,F(2,3)),(11,7,2,F(3,5)),(6,8,1,F(4,7))):
        w=[F(1,2)]*d
        for x,y in product((F(-3),F(-1,4),F(0),F(1,3),F(3,4),F(5,4),F(4)),repeat=2):
            w[0],w[1]=x,y
            expanded+=sorted_law(d,n,j,b,w,True)
            cases+=1
    w=[F(-11,10)]+[F(7,10)]*8
    # d=9, j=2, b=2/3 gives S=4/3, delta=1/6, hence w=12t-7/2.
    assert sorted_law(9,4,2,F(2,3),w)
    print('PASS two-layer sorted sums and signed expansions',cases+1,'cases,',expanded+1,'outside coordinate box',flush=True)


def block_triggers():
    cases=0
    for L in (4,7,11):
        y=[1-F(i+1,4*L*L)for i in range(L-1)]+[F(1,7)]
        for scale in (F(1),F(3,4),F(2,5)):
            D=[scale*min(u,1-u)for u in y]
            q=[v/(u+v)for u,v in zip(y,D)]
            assert sum(q)<=1
            b=[(v,(1-v)/2,(1-v)/2)for v in y]
            v=[(x,-x/2,-x/2)for x in D]
            P=[(row[0]+F(1,10000),row[1],row[2]-F(1,10000))for row in b]
            # Enumerate the inactive state and each possible single trigger.
            for i,j in combinations(range(L),2):
                for a,c in product(range(3),repeat=2):
                    z=F(0)
                    for k,prob in enumerate(q+[1-sum(q)]):
                        def mean(r,h):
                            selfp=(y[r]+D[r])*(k!=r)
                            cond=selfp if h==0 else (1-selfp)/2
                            return (cond+2*P[r][h]-b[r][h])/2
                        z+=prob*mean(i,a)*mean(j,c)
                    assert z-P[i][a]*P[j][c]==-v[i][a]*v[j][c]/4
                    cases+=1
    print('PASS block triggers and independent marginal restoration',cases,'pair entries',flush=True)


def conditional_groups():
    cnt=0
    for m,n in ((8,2),(12,3),(16,4)):
        # sqrt(n/m)=1/2. Nonuniform weights include repeated candidates.
        xi=F(1,2)
        cand=[(m-1,m-1),(m-1,m-3),(m-2,m-1),(m-3,m-2),(m-2,m-2)]
        W=[]
        for i,pair in enumerate(cand):
            W.append([])
            for g in pair:
                Z=[k for k,c in enumerate(cand)if g in c and i!=k]
                w=[F(int(k==g))+xi*int(k in Z)for k in range(m)]
                W[i].append([x/sum(w)for x in w])
        t=F(n-2,m-2)
        for i,j in combinations(range(len(cand)),2):
            for a,b in product(range(2),repeat=2):
                x,y=W[i][a],W[j][b]
                assert sum(x)==sum(y)==1 and x[i]==y[j]==0
                pairs=[((sum(x[k]for k in S)-t)/(1-t),(sum(y[k]for k in S)-t)/(1-t))
                       for S in combinations(range(m),n)if i in S and j in S]
                assert sum(u for u,v in pairs)==len(pairs)*x[j]
                assert sum(v for u,v in pairs)==len(pairs)*y[i]
                inner=sum(u*v for u,v in zip(x,y))
                expected=x[j]*y[i]+t/(1-t)*((m-2)*inner-(1-x[j])*(1-y[i]))/(m-3)
                assert sum(u*v for u,v in pairs)==len(pairs)*expected
                cnt+=1
    print('PASS block proposal weights and subset conditioning',cnt,'ordered candidate pairs',flush=True)


def tests():
    if not __debug__:raise RuntimeError('Run without -O')
    check_sorted()
    block_triggers()
    conditional_groups()


if __name__=='__main__':tests()
