"""Record exact integer cells entering and leaving the R6 guard."""
from fractions import Fraction as F
from csv import reader,writer
from pathlib import Path
from sys import argv
from review_band7_cells import cube_floor
from review_band7_cover import record as axis_record
from review_joint_cover import record as joint_record


def record(path,band):
    text=Path(path).read_text(encoding='utf-8-sig')
    if 'joint subdivision with signed shift ' in text:
        return joint_record(path,band)
    return axis_record(path,band)


def table(path):
    with open(path,encoding='utf-8-sig',newline='') as source:
        rows=reader(source)
        assert next(rows)==['d','lo','hi_empty_means_infinity']
        for d,lo,hi in rows:
            d,lo,hi=int(d),int(lo),int(hi) if hi else None
            assert lo>0 and (hi is None or hi>=lo)
            if 216<=d<343:
                yield d,lo,hi


def verify(base,coverage,output,*logs):
    initial=set()
    for d,l,h in table(base):
        assert h is not None
        initial.update((d,n) for n in range(l,h+1))
    for d,l,h in table(coverage):
        initial-={(j,n) for j,n in initial if j==d and l<=n and (h is None or n<=h)}
    for d,n in initial:
        assert (764*n)**3<=10**9*d*d<=(819*n)**3
    print('input',base,coverage,len(initial))
    proved=set()
    for file in logs:
        (r,s,x,z),meta=record(file,6)
        cells={(d,n) for d,n in initial if r**3<=d<=s**3 and (x*n)**3<=d*d<=(z*n)**3}
        print('source',file,r,s,x,z,'cells',len(cells),'new',len(cells-proved),*meta)
        proved|=cells
    left=initial-proved
    for j in range(48,56):
        part=sorted((cube_floor(10**12*d*d,n),d,n) for d,n in left if j**3<=512*d<(j+1)**3)
        print('r',F(j,8),F(j+1,8),'remaining',len(part),
              'low',part[0] if part else '-','high',part[-1] if part else '-')
    print('PASS integer check initial',len(initial),'proved',len(proved),'residual',len(left))
    assert proved|left==initial and not proved&left
    if output!='-':
        assert logs
        rows=[]
        for d,n in sorted(proved):
            if rows and rows[-1][0]==d and rows[-1][2]+1==n:
                rows[-1][2]=n
            else:rows.append([d,n,n])
        assert proved=={(d,n) for d,l,h in rows for n in range(l,h+1)}
        with open(output,'x',encoding='utf-8',newline='') as out:
            w=writer(out)
            w.writerow(['d','lo','hi_empty_means_infinity'])
            w.writerows(rows)
        print('saved',output,'segments',len(rows))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify(*argv[1:])
