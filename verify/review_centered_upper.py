"""Replay the designated upper-band small-variance tests with prefix use forbidden.

Run python -B -u review_centered_upper.py [6 7 8 9 10 15].
The final test uses the r >= 15 estimates, including 18, 20, 25 and 30.
Neither the optional uniform-prefix proof nor any high-band axis search is run.
"""
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from json import loads
from os import chdir
from pathlib import Path
from runpy import run_path
import review_peel
from review_band4_replay import clean


# r range, c, f, nominal c, e, f0, maximum absolute shift for f=f0, floor k
rows=(
    ('4/5',  '.185 .29 .179 .625 .18 .63 .208'),
    ('6',    '.185 .29 .16  .503 .19 .64 .215'),
    ('7',    '.185 .29 .17  .91  .19 .64 .215'),
    ('8',    '.185 .29 .15  .91  .19 .64 .215'),
    ('9a',   '.175 .29 .13  .87  .21 .35 .215'),
    ('9b',   '.17  .29 .13  .87  .21 .35 .215'),
    ('10',   '.161 .29 .12  .846 .21 .35 .215'),
    ('12',   '.156 .29 .12  .82  .21 .35 .215'),
    ('15',   '.14  .29 .12  .805 .21 .35 .215'),
    ('18',   '.136 .25 .12  .80  .21 .35 .215'),
    ('20',   '.13  .25 .12  .79  .21 .35 .215'),
    ('25',   '.13  .25 .12  .78  .21 .35 .215'),
    ('30+',  '.12  .25 .12  .785 .18 .28 .20'),
)


def constants():
    for band,values in rows:
        c,f,a,e,h,s,k=map(F,values.split())
        assert 0<a<=c and 0<=f<1 and 0<e<1 and F('.18')<=h<=F('.21')
        assert h+(F(1,4)-h)*s*s<=k
        margin=min(c*c*(1-f*y)-a*a*(1-y/4) for y in (F(0),e))
        assert margin>=0
        if band=='7':
            assert F('.175')**2*(1-f*e)>=a*a*(1-e/4)
        if band in ('15','18','20','25','30+'):
            T=F('.53')*15**2
            assert e<=F('.805') and T-e/(a*a*(1-e/4))>2*F('.15')
        print('PASS mass endpoints',band,'cut',c,'nominal',a,'margin',margin,flush=True)


def read(path):
    return Path(path).read_text(encoding='utf-8-sig')


def cases():
    jobs=loads(read('review_band67_bridge1.json'))['jobs']
    result={}
    for band in ('6','7'):
        src,cmd=jobs[f'R{band}-small']
        assert cmd[0]==f'review_band{band}_small.py'
        result[band]=cmd,read(src).splitlines()
    lines=read('review_local_small10_2.log').splitlines()
    assert len(lines)==8 and 'cut >= min' in lines[6]
    for j,band in enumerate(('10','9','8')):
        assert lines[2*j].startswith(f'PASS {band} <= r <= ')
        result[band]=['review_local_small10.py',band],lines[2*j:2*j+2]
    result['15']=['review_local_small.py'],read('review_local_small1.log').splitlines()
    return {k:result[k] for k in ('6','7','8','9','10','15')}


def forbid_prefix(*args,**kwargs):
    raise RuntimeError('Greedy prefix not available for centered subsets')


def replay(names):
    tests=cases()
    names=names or list(tests)
    assert len(names)==len(set(names)) and all(k in tests for k in names)
    old=review_peel.prefix,sys.argv
    try:
        review_peel.prefix=forbid_prefix
        for k in names:
            cmd,ref=tests[k]
            print('BEGIN no prefix',k,'python -B -u',' '.join(cmd),flush=True)
            stream=StringIO()
            sys.argv=cmd.copy()
            with redirect_stdout(stream):
                run_path(cmd[0],run_name='__main__')
            got=clean(stream.getvalue().splitlines())
            assert got==clean(ref),(k,got,clean(ref))
            assert review_peel.prefix is forbid_prefix
            for line in got:print(line)
            print('PASS no prefix',k,'stable lines',len(got),flush=True)
        print('PASS no prefix upper',len(names),names,flush=True)
    finally:
        review_peel.prefix,sys.argv=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    chdir(Path(__file__).resolve().parent)
    constants()
    replay(sys.argv[1:])
