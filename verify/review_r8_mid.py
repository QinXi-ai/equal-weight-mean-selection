"""Joint R8 guard on the budget range .50 through .71."""
from fractions import Fraction as F
from json import dump
from pathlib import Path
from sys import argv


def plan():
    cfg=(
        ('a','8','8.125','.50 .54 .58 .62 .655 .685 .71','.012 .012 .011 .011 .010 .0095'),
        ('b','8.125','8.375','.50 .545 .59 .635 .675 .71','.013 .013 .012 .011 .010'),
        ('c','8.375','8.625','.50 .555 .61 .665 .71','.014 .014 .013 .012'),
        ('d','8.625','9','.50 .56 .62 .67 .71','.016 .016 .015 .013'),
    )
    rows={}
    for tag,r,s,points,widths in cfg:
        z=points.split()
        assert F(z[0])==F('.50') and F(z[-1])==F('.71')
        for j,(x,y,w) in enumerate(zip(z[:-1],z[1:],widths.split(),strict=True)):
            assert F(x)<F(y)
            rows[tag+str(j)]=[r,s,x,y,w,'.185','.29']
    return rows


def recipe(path):
    files=['anchor_rational.py','guard_contrast.py','guard_axis_shift.py',
           'guard_spread_water.py','guard_two_contrasts.py','review_local_mass.py',
           'review_sign_verify.py','review_signs_128_v1.jsonl','review_r8_mid.py']
    jobs=[[f'shm_r8_mid_{key}.log',['review_r8_mid.py',key]] for key in plan()]
    assert all(Path(f).is_file() for f in files)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


def run(names):
    import guard_axis_shift as g
    rows=plan()
    names=names or list(rows)
    assert len(names)==len(set(names)) and all(k in rows for k in names)
    print('R8 mid',g.F.__name__,'jobs',names,flush=True)
    g.table()
    area=F(0)
    for key in names:
        r,s,l,h,*_=map(F,rows[key])
        g.sector(*rows[key],limit=15000)
        area+=(1/r-1/s)*(h-l)
    if len(names)==len(rows):assert area==(F(1,8)-F(1,9))*F('.21')
    print('PASS R8 mid',names,'area',area,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(argv[2])
    else:run(argv[1:])
