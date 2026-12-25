"""Exact tests for Sections 8 and 9 of REVIEW_WEIGHTED_SHARP_ZH.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random
from audit_weighted_cap import dot,psd
from review_weighted_sharp import laplace,project


def check(atoms,p,c,limit,packing=False):
    I=range(len(p))
    mu=dot(p,c)
    assert all(w>0 and set(x)<={0,1} for w,x in atoms)
    assert sum(w for w,x in atoms)==1
    assert all(sum(w*x[i] for w,x in atoms)==p[i] for i in I)
    V=[[c[i]*c[j]*(sum(w*x[i]*x[j] for w,x in atoms)-p[i]*p[j])
        for j in I] for i in I]
    if packing:
        assert all(dot(c,x)<=limit for w,x in atoms)
        psd([[int(i==j)*p[i]*c[i]-V[i][j] for j in I] for i in I])
    else:
        assert all(abs(dot(c,x)-mu)<=limit for w,x in atoms)
        psd(laplace(V))


def packed(q,c):
    assert max(q)<=F(1,2) and dot(q,c)<=F(1,2)
    cells=[(F(1),F(0),[0]*len(q))]
    for i in sorted(range(len(q)),key=lambda j:-c[j]):
        nxt=[]
        remain=q[i]
        for w,z,x in cells:
            u=min(w,remain) if z+c[i]<=1 else F(0)
            if u:
                y=x[:]
                y[i]=1
                nxt.append((u,z+c[i],y))
                remain-=u
            if u<w:nxt.append((w-u,z,x))
        assert remain==0
        cells=nxt
    out=[(w,x) for w,z,x in cells]
    check(out,q,c,F(1),True)
    return out


def mixed(L,t,upper,cn,stats):
    ch=[F(1)]*4
    P=(1-upper)*sum(ch)
    A=(L-P)/t
    low=A/sum(cn)
    if not (1>upper>=1/(1+t)>low>0 and L-F(1,2)<P<L):return
    assert 1<=L*t and t<=(2*L-1)/(2*L*L-2*L+1)
    p=[low]*len(cn)+[upper]*len(ch)
    c=cn+ch
    if dot(c,p)>L*L:return
    assert dot(c,[min(v,1-v) for v in p])>L
    plus=tuple((1+t)*low for _ in cn)
    out=[(w/2,x+[1]*len(ch)) for w,x in project(plus,tuple(cn))[0]]
    R,S=2*P,(1-t)*A
    q=[(1-t)*low]*len(cn)
    for w,x in packed(q,cn):
        s=R+dot(x,cn)-S
        h=tuple(2*(1-upper)*s/R for _ in ch)
        assert min(h)>=0 and max(h)<=1
        for u,y in project(h,tuple(ch))[0]:
            out.append((w*u/2,x+[1-z for z in y]))
    check(out,p,c,L+1)
    stats['packed laws']+=1
    stats['packed atoms']+=len(out)
    stats['packed raw mass above one']+=int(sum(q)>1)
    stats['packed exact tau0']+=int(t==(2*L-1)/(2*L*L-2*L+1))


def pairs(p,c):
    # The examples use at most two occupied labels, or a small total
    # weight in which the product law already obeys the one-sided cap.
    I=range(len(p))
    out=[]
    if sum(p)<=1:
        for i in I:
            for j in range(i):
                out.append((p[i]*p[j],[int(k in (i,j)) for k in I]))
            out.append((p[i]*(1-sum(p)+p[i]),[int(k==i) for k in I]))
        out.append((1-sum(w for w,x in out),[0]*len(p)))
    else:
        for x in product((0,1),repeat=len(p)):
            w=F(1)
            for v,z in zip(p,x):w*=v if z else 1-v
            out.append((w,list(x)))
    out=[(w,x) for w,x in out if w]
    assert all(w>0 and dot(c,x)<=dot(c,p)+2 for w,x in out)
    assert sum(w for w,x in out)==1
    assert all(sum(w*x[i] for w,x in out)==p[i] for i in I)
    assert all(sum(w*x[i]*x[j] for w,x in out)==p[i]*p[j] for i in I for j in range(i))
    return out


def rare(pa,ca,ph,ch,pb,cb,stats):
    theta=F(6,7)
    a,b0,b1=dot(pa,ca),dot(ph,ch),dot(pb,cb)
    if a+b0+b1>=1 or a<=theta:return
    assert max(pa+ph+pb)<=F(1,2) and min(ph)>F(1,3) and max(pb)<=F(1,3)
    out=[]
    pi=[F(0)]*3
    for wa,x in pairs(pa,ca):
        for wh,y in pairs(ph,ch):
            T=dot(ca,x)-a+theta-dot(ch,y)+b0
            if T<0:
                states=project(tuple(pb),tuple(cb))[0]
                j=0
            elif T<2*b1:
                states=pairs(pb,cb)
                j=1
            else:
                states=[(v/3,z) for v,z in pairs([3*q for q in pb],cb)]
                states.append((F(2,3),[0]*len(pb)))
                j=2
            assert j>=3*T-3*T*T/4 or j==2 and 3>=3*T-3*T*T/4
            pi[j]+=wa*wh
            for v,z in states:
                out.append((wa*wh*v,x+[1-u for u in y+z]))
    assert pi[1]+3*pi[2]>=F(249,196)
    check(out,pa+[1-z for z in ph+pb],ca+ch+cb,F(20,7))
    stats['rare laws']+=1
    stats['rare atoms']+=len(out)
    stats['all three stages']+=int(min(pi)>0)


def verify():
    stats=Counter()
    rng=Random(301)
    for i in range(80):
        raw=[F(rng.randrange(1,13),24) for _ in range(8)]
        c=[F(rng.randrange(1,13),12) for _ in raw]
        q=[x/max(1,2*dot(raw,c)) for x in raw]
        packed(q,c)
        stats['standalone packing']+=1
    L=F(13,7)
    for t in (F(3,5),F(5,8),F(133,205)):
        for upper in (F(5,8),F(16,25),F(13,20)):
            for c in ([F(1),F(1,2)],
                      list(map(F,('1','.25','.15','.1','.05','.05','.05','.05')))):
                mixed(L,t,upper,c,stats)
    for a in (F(7,8),F(9,10),F(37,40),F(19,20)):
        pa=[F(1,5),F(3,10),a-F(1,2)]
        for b0 in (F(1,100),F(3,100),F(5,100)):
            for pb,cb in (([F(1,100),F(2,100)],[F(1),F(3,4)]),
                          ([F(1,3),F(1,20)],[F(1,10),F(1,2)]),
                          ([F(1,80),F(1,40),F(1,60)],[F(1),F(1),F(3,4)])):
                rare(pa,[F(1)]*3,[F(2,5)],[b0*F(5,2)],pb,cb,stats)
    assert min(stats.values())>0
    print('PASS capacity and conditional rare events',dict(stats))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify()
