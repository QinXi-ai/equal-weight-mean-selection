"""Quick diagnostics only, reusing rounded water constants from an existing log.

This module never runs the volume verifier. Its output must not be used for
coverage. Use a normal axis entry to recompute exact water and verify a region.
"""
from ast import literal_eval
from collections import Counter
from importlib import import_module
from pathlib import Path
from sys import argv
from anchor_rational import F
import review_band5 as water
import review_band5_grid as grid
import review_band6_chi as chi
from review_band6_diag import points


def run(source,entry,bins,choose='all'):
    lines=Path(source).read_text(encoding='utf-8-sig').splitlines()
    raw=next(l for l in lines if l.startswith('outward millionths '))
    stats=literal_eval(raw.removeprefix('outward millionths '))
    pre={k:F(v,10**6) for k,v in stats.items()}
    params=next(l for l in lines if l.startswith('BEGIN axis ')).split()[2:9]
    assert pre['scale']==5 and bins>=1
    assert pre['x']==F(params[2]) and pre['z']==F(params[3])
    target=import_module(entry)
    g=target.g
    def probe(depth,limit):
        for index,point in enumerate(points):
            if choose!='all' and str(index) not in choose.split(','):continue
            left,right=g.capBackup[0],g.ubChi
            b=tuple(map(F,point))
            counts=Counter()
            for j in range(bins):
                a,c=left+(right-left)*j/bins,left+(right-left)*(j+1)/bins
                result=grid.inner(b+(a,c))
                if isinstance(result,str):
                    counts[result]+=1
                    raw=grid.inner(b+(a,c),debug=True)
                    extra=raw if isinstance(raw,str) else round(float(raw.get('ratio',0)),5)
                    print('residual',index,j,round(float(a),5),round(float(c),5),result,extra,flush=True)
                else:counts['verified' if result else 'empty']+=1
            assert sum(counts.values())==bins
            print('point',index,point,dict(counts),flush=True)
        return False
    old=water.verify,chi.diagnostic
    try:
        print('DIAGNOSTIC ONLY',source,entry,bins,choose,flush=True)
        water.verify=lambda *args:pre.copy()
        chi.diagnostic=probe
        result=target.run(*(params+['64','5','mean']),diagnostic=True)
        assert result is False
    finally:water.verify,chi.diagnostic=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    run(argv[1],argv[2],int(argv[3]),*argv[4:])
