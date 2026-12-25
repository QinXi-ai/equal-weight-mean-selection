"""Exact replay of the balanced-subset profiles and count multipliers."""
import csv
import sys
import json
from fractions import Fraction as F
from pathlib import Path
from finite_bridge_atomic_rows import shapes,rank,record,restore
from finite_bridge_twin import HEAD,save,aggregate,load_bands,baseline
from finite_bridge_strata_guard import try_cell


def paths(idx):
    return [Path(f'finite_bridge_strata_{part}_{idx}.{ext}') for part,ext in
            [('rows','csv'),('profiles','json'),('duals','csv'),('bands','csv')]]


def write(jpath,dpath,data):
    lines=[]
    for row,mode,profiles,atoms in sorted(data):
        d,n=row[:2]
        obj=[[str(z),str(R),str(C0),[[L,str(lo),str(s)] for L,lo,s in cond]]
             for z,R,C0,cond in (profiles[k] for k in sorted(profiles))]
        lines.append(json.dumps([d,n,mode,obj],separators=(',',':')))
    jpath.write_text('\n'.join(lines)+'\n',encoding='ascii')
    record(dpath,[(row,mode,atoms) for row,mode,profiles,atoms in data])


def read(idx):
    rows,jpath,dpath,summary=paths(idx)
    dual=restore(dpath)
    data={}
    for line in jpath.read_text(encoding='ascii').splitlines():
        if not line:continue
        d,n,mode,entries=json.loads(line)
        assert (d,n) not in data and type(d) is int and type(n) is int
        profiles={}
        for z,R,C0,cond in entries:
            assert type(z) is str and type(R) is str and type(C0) is str
            assert F(z) not in profiles and all(type(L) is int and type(lo) is str and
                type(s) is str for L,lo,s in cond)
            profiles[F(z)]=(F(z),F(R),F(C0),tuple((L,F(lo),F(s)) for L,lo,s in cond))
        assert profiles
        data[d,n]=(mode,profiles)
    with rows.open(encoding='ascii') as f:
        rr=csv.reader(f)
        assert tuple(next(rr))==HEAD
        prev=(0,0)
        for d,n,e,h,H,m,z in rr:
            d,n,e,h,H,m=map(int,(d,n,e,h,H,m))
            assert e==n and (d,n)>prev
            prev=(d,n)
            mode,profiles=data.pop((d,n))
            mode1,atoms=dual.pop((d,n))
            assert mode==mode1
            kind,tool=mode.split('/')
            assert kind in ('joint','minimum') and (kind=='joint' or not atoms)
            yield (d,n,h,H,m,F(z),tool),kind=='joint',profiles,atoms
    assert not data and not dual


def verify(base,idx):
    data=[]
    total=profiles_count=thresholds=0
    for rec,joint,cert,atoms in read(idx):
        d,n,h,H,m,z,tool=rec
        assert not any(l<=n and (r is None or n<=r) for l,r in base.get(d,()))
        mode,used,trace,fail,stats=try_cell(rec,joint,cert,atoms)
        assert mode=='exchange' and used==cert and not fail,(d,n,mode)
        assert {tuple(x[:4]):tuple(x[4]) for x in trace}==atoms,(d,n)
        total+=len(atoms)
        profiles_count+=len(cert)
        thresholds+=sum(len(p[-1]) for p in cert.values())
        data.append((d,n,n,h,H,m,z))
    assert aggregate(data,base)==load_bands(paths(idx)[-1])
    print('PASS strata cells',len(data),'profiles',profiles_count,
          'thresholds',thresholds,'rectangles',total,flush=True)


def search(base,idx,source,low,high,*targets):
    rows,jpath,dpath,summary=paths(idx)
    assert not any(p.exists() for p in (rows,jpath,dpath,summary))
    methods=(False,) if '--minimum' in targets else (True,) if '--joint' in targets else (False,True)
    goals={tuple(map(int,r.split(','))) for r in targets if not r.startswith('--')}
    candidates=[rec for rec in shapes(source) if int(low)<=rec[0]<=int(high)
                and not any(l<=rec[1] and (r is None or rec[1]<=r)
                    for l,r in base.get(rec[0],()))
                and (not goals or rec[:2] in goals)]
    assert len({r[:2] for r in candidates})==len(candidates)
    scores=rank('finite_bridge_geocaps_1.log')
    candidates.sort(key=lambda v:scores.get(v[:2],.39)-float(v[-2]))
    print('proposals',len(candidates),flush=True)
    data=[]
    for j,rec in enumerate(candidates):
        d,n,h,H,m,z0,tool=rec
        cert=None
        for joint in methods:
            trial=try_cell(rec,joint,cert)
            if trial is None:break
            mode,profiles,atoms,fail,stats=trial
            if not profiles:break
            cert=profiles
            if mode=='exchange':
                assert not fail
                name=('joint' if joint else 'minimum')+'/'+tool
                data.append(((d,n,n,h,H,m,z0),name,profiles,atoms))
                if len(data)%10==1:write(jpath,dpath,data)
                break
        note=(mode,len(profiles),len(atoms),fail) if trial else None
        print('trial',j,d,n,joint,note,len(data),flush=True)
        with Path(f'finite_bridge_strata_progress_{idx}.log').open('a',encoding='ascii') as f:
            print('trial',j,d,n,joint,note,len(data),file=f)
    write(jpath,dpath,data)
    save(rows,summary,[entry[0] for entry in data],base)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    _,mode,prior,idx,*args=sys.argv
    if mode=='check':verify(baseline(prior),idx)
    elif mode=='search':search(baseline(prior),idx,*args)
    else:raise ValueError(mode)
