"""R8 budget intervals below .50 and above the original axis rectangles."""
from fractions import Fraction as F
from json import dump
from os import environ
from pathlib import Path
from sys import argv
from review_local_mass import up


bands=(
    ('a','8','8.125','0 .06 .12 .18 .24 .30 .36 .42 .46 .50','.012',
     '.767 .774 .781 .789','.006'),
    ('b','8.125','8.375','0 .07 .14 .21 .28 .35 .41 .46 .50','.013',
     '.765 .772 .779 .786','.0065'),
    ('c','8.375','8.625','0 .08 .16 .24 .32 .40 .45 .50','.014',
     '.761 .768 .774 .780','.007'),
    ('d','8.625','9','0 .09 .18 .27 .36 .43 .50','.015',
     '.758 .764 .770 .775','.008'),
)


def onset(r,z):
    c=1/z
    assert r>=8 and 0<z<=F('.797') and c*r*r>10
    bound=c*up(c)/2+3*c/(2*r)+F(12,5)*up(c)/r**2+(1+20*up(z)/r)/r**3
    assert bound<1,(r,z,bound)
    return bound


def plan():
    rows={}
    for tag,r,s,x,w,y,v in bands:
        onset(F(r),F(y.split()[-1]))
        for group,points,width in (('lo',x,w),('hi',y,v)):
            z=points.split()
            for j,(l,h) in enumerate(zip(z,z[1:])):
                assert F(l)<F(h)
                rows[group+tag+str(j)]=[r,s,l,h,width,'.185','.29']
    assert len(rows)==42
    return rows


def recipe(path,engine):
    assert engine in ('default','fraction')
    files=['anchor_rational.py','guard_contrast.py','guard_axis_shift.py',
           'guard_spread_water.py','guard_two_contrasts.py','review_local_mass.py',
           'review_sign_verify.py','review_signs_128_v1.jsonl','review_r8_edges.py',
           'review_r8_wide.py','review_r8_zero.py']
    jobs=[[f'shm_r8_edges_{engine}_{key}.log',['review_r8_edges.py',engine,key]]
          for key in plan()]
    assert all(Path(f).is_file() for f in files)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':20},dst,indent=1)
        dst.write('\n')


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':environ['COLT_FRACTION']='1'
    import review_r8_wide as wide
    import review_r8_zero as zero
    g=wide.g
    if engine=='fraction':assert g.F is F
    rows=plan()
    names=names or list(rows)
    assert len(names)==len(set(names)) and all(k in rows for k in names)
    print('R8 edges',g.F.__name__,'jobs',names,flush=True)
    g.table()
    area=F(0)
    old=wide.no_pruning
    try:
        wide.no_pruning=zero.geometry_slices
        for key in names:
            r,s,l,h,*_=map(F,rows[key])
            rule=wide.sector if key.startswith('lo') else g.sector
            rule(*rows[key],limit=15000)
            area+=(1/r-1/s)*(h-l)
    finally:wide.no_pruning=old
    print('PASS R8 edges',names,'area',area,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])
