"""Validate band-7 log structure, map proved rectangles to the actual integer gaps.

This is an integer coverage check. Replay the axis program to verify each proof.
"""
from ast import literal_eval
from collections import Counter,defaultdict
from csv import writer
from fractions import Fraction as Q
from pathlib import Path
from sys import argv
from review_band7_cells import missing


def record(filename,band=7):
    rows=Path(filename).read_text(encoding='utf-8-sig').splitlines()
    def unique(prefix):
        hits=[v for v in rows if v.startswith(prefix)]
        assert len(hits)==1,(filename,prefix,len(hits))
        return hits[0].split()
    assert all('FAIL' not in v and 'Traceback' not in v for v in rows)
    unique('PASS preliminary')
    begin=unique('BEGIN axis ')
    end=unique('END axis ')
    pars=begin[2:10]
    assert pars==end[2:10] and end[10:12]==['passed','True']
    assert pars[-1] in ('polyfast','polydirect','polymean')
    r,s,x,z,width,cut,fall=map(Q,pars[:7])
    assert band in (6,7) and band<=r<s<=band+1 and Q(1,2)<=x<z<=Q('.823') and width>0
    assert fall==Q('.29')
    if band==7:assert cut==Q('.185')
    else:
        assert Q('.764')<=x<z<=Q('.819')
        assert cut>=Q('.16')
        assert cut**2*(1-Q('.503')*fall)>=Q('.16')**2*(1-Q('.503')/4)
    pro=unique('PASS profile ')
    assert pro[2:7]==pars[:5] and pro[7::2]==['leaves','excluded','depth','volume']
    n0,skip0,d0=map(int,pro[8:13:2])
    assert 0<=skip0<n0 and 0<=d0<=57
    assert Q(pro[-1])==(1/r-1/s)*(z-x)*2
    axis=unique('PASS axis verification ')
    assert axis[3::2]==['leaves','excluded','depth','volume']
    n,skip,d=map(int,axis[4:9:2])
    volume=Q(axis[-1])
    assert 0<=skip<n and 0<=d<=54 and 0<volume<=Q('10.5')
    outward=[literal_eval(v.removeprefix('outward millionths ')) for v in rows
             if v.startswith('outward millionths ')]
    assert len(outward)==2
    pre,post=outward
    assert all(type(v) is int for v in list(pre.values())+list(post.values()))
    assert pre['scale']==band*10**6
    assert 0<post['ratio']<=10**6 and max(post['X'],post['R'])<=500000
    assert post['anchor']<=10**6 and post['energy']<=10**6
    return (r,s,x,z),(n0,skip0,d0,n,skip,d,volume,post['ratio'])


def summarize(base,table,files,output=None):
    gaps=missing(table,base=base)
    original=set(gaps)
    hits=Counter()
    allcells=set()
    for path in files:
        (r,s,x,z),meta=record(path)
        cells={(d,n) for d,n in original if r**3<=d<=s**3 and (n*x)**3<=d*d<=(n*z)**3}
        new=gaps&cells
        print('source',path,'sector',r,s,x,z,'total',len(cells),'new',len(new),
              'profile and axis',*meta,flush=True)
        allcells.update(cells)
        hits.update(cells)
        gaps-=cells
    assert set(hits)==allcells and gaps==original-allcells
    assert len(allcells)+len(gaps)==len(original)
    print('PASS integer check',base,table,'initial',len(original),'proved',len(allcells),
          'residual',len(gaps),'overlap',sum(h-1 for h in hits.values()))
    by_d=defaultdict(list)
    for d,n in sorted(gaps):by_d[d].append(n)
    for j in range(56,64):
        part=[(d,n) for d,n in gaps if j**3<=512*d<(j+1)**3]
        print('residual band',Q(j,8),Q(j+1,8),len(part))
    if output:
        # Emit only cells justified by both a target row and a proved sector.
        compact=[]
        for d,n in sorted(allcells):
            if compact and compact[-1][0]==d and compact[-1][2]+1==n:
                compact[-1][2]=n
            else:compact.append([d,n,n])
        assert allcells=={(d,n) for d,l,h in compact for n in range(l,h+1)}
        with open(output,'x',encoding='utf-8',newline='') as f:
            w=writer(f)
            w.writerow(['d','lo','hi_empty_means_infinity'])
            w.writerows(compact)
        print('saved',output,'segments',len(compact))
    return allcells,gaps


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if len(argv)<5:raise SystemExit('base table output-or-dash successful-logs...')
    summarize(argv[1],argv[2],argv[4:],None if argv[3]=='-' else argv[3])
