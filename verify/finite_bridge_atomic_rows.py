"""Prove and replay cells with integer dual witnesses in both large counts."""
import csv
from fractions import Fraction as F
import sys
from finite_bridge_atomic import Guard
from finite_bridge_twin import (HEAD,trial,values,baseline,save,aggregate,load_bands)
import finite_bridge_tight as tight
import finite_bridge_center as center
import finite_bridge_gradient as gradient
import finite_bridge_offset as offset


TOOLS={t.__name__:t for t in (tight,center,gradient,offset)}


def one(rec,replay=None):
    d,n,h,H,m,z,tool=rec
    vv=values(d,n,n,h)
    assert vv
    g=Guard(d,n,vv[0],replay=replay)
    def exact(dd,nn,X):
        assert (d,n,X.lo,X.hi)==(dd,nn,vv[0].lo,vv[0].hi)
        return g
    result=trial(d,n,h,H,m,z,end=n,fine=TOOLS[tool],guard=exact)
    if result is None:return None,[],g.stats
    return (d,n,n,h,H,m,z),g.atoms,g.stats


def shapes(path):
    with open(path,encoding='ascii') as f:
        rows=csv.reader(f)
        assert tuple(next(rows))==('d','n','h','H','m','cap','shape_only')
        for d,n,h,H,m,z,tool in rows:
            yield int(d),int(n),int(h),int(H),int(m),F(z),tool


def rank(path):
    with open(path,encoding='ascii') as f:
        scores={}
        for row in f:
            d,n,_,z=row.split()
            scores[(int(d),int(n))]=int(z)/1e4 if z.isnumeric() else .45
        return scores


def record(path,data):
    with open(path,'w',encoding='ascii',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(('d','n','strategy','a','c','z','u','integer_multipliers'))
        for rec,tool,atoms in sorted(data):
            wr.writerow((*rec[:2],tool,'','','','',''))
            for a,c,z,u,y in atoms:
                wr.writerow((*rec[:2],tool,a,c,z,u,' '.join(map(str,y))))


def restore(path):
    with open(path,encoding='ascii') as f:
        rows=csv.reader(f)
        assert tuple(next(rows))==('d','n','strategy','a','c','z','u','integer_multipliers')
        rec={}
        for d,n,tool,a,c,z,u,y in rows:
            k=(int(d),int(n))
            if not y:
                assert k not in rec
                rec[k]=(tool,{})
            else:
                assert rec[k][0]==tool
                key=tuple(map(F,(a,c,z,u)))
                vals=tuple(map(int,y.split()))
                assert rec[k][1].setdefault(key,vals)==vals
        return rec


def check(base,csvpath,dual,summary):
    data=[]
    history=restore(dual)
    atoms=0
    with open(csvpath,encoding='ascii') as f:
        rows=csv.reader(f)
        assert tuple(next(rows))==HEAD
        for d,n,r,h,H,m,z in rows:
            d,n,r,h,H,m=map(int,(d,n,r,h,H,m))
            assert n==r and (not data or data[-1][:2]<(d,n))
            assert not any(l<=n and (c is None or c>=n) for l,c in base.get(d,()))
            tool,cert=history.pop((d,n))
            result,trace,_=one((d,n,h,H,m,F(z),tool),cert)
            assert result==(d,n,n,h,H,m,F(z)),(d,n,tool)
            assert {tuple(x[:4]) for x in trace}==set(cert)
            data.append(result)
            atoms+=len(cert)
    assert not history
    assert aggregate(data,base)==load_bands(summary)
    print('PASS atomic cells',len(data),'dimensions',len(set(t[0] for t in data)),
          'dual rectangles',atoms)


def search(base,csvpath,dual,summary,source,low,high,scores):
    data=[]
    selected=[v for v in shapes(source) if int(low)<=v[0]<=int(high)
              and not any(a<=v[1] and (b is None or b>=v[1]) for a,b in base.get(v[0],()))]
    hints=rank(scores)
    selected.sort(key=lambda v:hints.get(v[:2],.39)-float(v[-2]))
    print('proposals',len(selected),flush=True)
    for j,rec in enumerate(selected):
        result,atoms,stats=one(rec)
        if result is not None:
            data.append((result,rec[-1],atoms))
            record(dual,data)
        print('trial',j,*rec[:2],float(rec[-2]),bool(result),len(atoms),len(data),
              dict(stats),flush=True)
    record(dual,data)
    save(csvpath,summary,sorted(t[0] for t in data),base)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    if '--joint' in sys.argv:
        from finite_bridge_joint import Guard
        sys.argv.remove('--joint')
    _,mode,base,csvpath,dual,summary,*rest=sys.argv
    if mode=='search':search(baseline(base),csvpath,dual,summary,*rest)
    elif mode=='check':check(baseline(base),csvpath,dual,summary)
    else:raise ValueError(mode)
