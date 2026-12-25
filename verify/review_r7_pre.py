"""R7 preliminary water, small variance and direct exclusion at the upper end."""
import ast
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
import os
from sys import argv
from review_onset_square import check


def run():
    import review_band7_small as small
    import review_band7 as water
    import review_peel
    def reject(*args,**kwargs):raise AssertionError('Prefix bounds disabled')
    old=review_peel.prefix
    out=StringIO()
    try:
        review_peel.prefix=reject
        with redirect_stdout(out):small.verify()
    finally:review_peel.prefix=old
    ref='review_band7_smallF1.log' if water.F is F else 'review_band7_small1.log'
    lines=out.getvalue().splitlines()
    assert lines==Path(ref).read_text(encoding='utf-8-sig').splitlines()
    assert lines[1]=='PASS profile 7 8 0 823/1000 2/25 leaves 1769 excluded 768 depth 23 volume 823/28000'
    p=ast.literal_eval(lines[2].removeprefix('outward millionths '))
    assert p['defect']<=760000 and p['e']<=910000 and 0<p['tcap']<333333
    assert p['T']>=400000 and p['C']>=217000 and p['U']>=487000 and p['H']>=370000
    assert p['b']>=778000 and p['tau']<=273000
    assert lines[3]=='PASS 7 <= r <= 8, cut >= 17/100 boxes 2154 excluded 363 depth 22 volume 2469/10000'
    assert lines[4]=="per 1e6: lower T0 2515544 upper M/T 880888 upper W/D if V'<1/4 693829 goal 8987/12950 k 43/200"
    assert F('.693829')<F(8987,12950)
    print('PASS R7 prerequisites',water.F.__name__,'water 1769 excluded 768 small 2154 excluded 363')
    check([(F(7),F(8),F('.823'))])
    out=StringIO()
    with redirect_stdout(out):
        assert water.verify(7,8,'.81','.823','.006')=={}
    result=out.getvalue().splitlines()
    assert result==['PASS profile 7 8 81/100 823/1000 3/500 leaves 61 excluded 61 depth 11 volume 13/28000']
    print(result[0])
    print('PASS R7 upper exclusion area',F(13,56000))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:]==['fraction']:os.environ['COLT_FRACTION']='1'
    else:assert len(argv)==1
    run()
