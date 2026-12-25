"""Recompute a designated fixed pair with the .179 total-mass proof in place.

This entry point does not call the greedy prefix bound. It checks that all
stable lines outside the new small-variance block agree with the old records.
"""
from contextlib import redirect_stdout
from io import StringIO
from json import loads
from os import chdir
from pathlib import Path
from sys import argv
import review_peel
import review_band4_axis as axis
from anchor_rational import F
from review_band4_bridge import PAIRS,lines
from review_band4_replay import clean
from review_band4_water import Target


def expected(pair):
    d,n=pair
    key=f'fixed-{d}-{n}'
    original=loads(Path('review_band4_bridge1.json').read_text(encoding='utf-8'))
    old,cmd=original['jobs'][key]
    assert cmd[0]=='review_band4_axis.py' and tuple(map(int,cmd[1:3]))==pair
    assert tuple(map(F,cmd[3:]))==(F('.0125'),8,64,65000,F('.185'),F('.29'))
    before=clean(lines(old))
    after=clean(lines('review_band45_noprefix2.log'))
    target=f'target {d} {n} '
    def start(rows):
        i,=(j for j,s in enumerate(rows) if s.startswith(target))
        assert rows[i+4].startswith('PASS small ') and rows[i+5].startswith("outward millionths {'T0':")
        return i
    i,j=start(before),start(after)
    assert before[i:i+4]==after[j:j+4]
    before[i+4:i+6]=after[j+4:j+6]
    return key,cmd,before


def replay(pair):
    assert pair in PAIRS
    key,cmd,ref=expected(pair)
    print('BEGIN centered',key,'nominal .179',' '.join(cmd),flush=True)
    old=Target.small,review_peel.prefix
    calls=[]
    def centered(self,data,nominal,actual,rate):
        assert self.pair==pair and (nominal,actual,rate)==tuple(map(F,('.16','.185','.29')))
        calls.append(self.pair)
        return old[0](self,data,F('.179'),actual,rate)
    stream=StringIO()
    try:
        Target.small=centered
        review_peel.prefix=lambda frac,*args:frac
        with redirect_stdout(stream):
            ok=axis.run(*cmd[1:])
    finally:
        Target.small,review_peel.prefix=old
    got=clean(stream.getvalue().splitlines())
    if not ok or calls!=[pair]:
        raise ValueError((key,ok,calls,got[-5:]))
    if got!=ref:
        for j,(a,b) in enumerate(zip(ref,got),1):
            if a!=b:raise ValueError((key,j,a,b))
        raise ValueError((key,len(ref),len(got)))
    print('PASS centered',key,'stable lines',len(got),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    chdir(Path(__file__).resolve().parent)
    pairs=tuple(tuple(map(int,p.split(','))) for p in argv[1:]) or PAIRS
    assert len(pairs)==len(set(pairs)) and set(pairs)<=set(PAIRS)
    for pair in pairs:replay(pair)
    print('PASS centered fixed',len(pairs),list(pairs))
