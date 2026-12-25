"""Replay the entire r=10..12 cover and verify its parameter tiling."""
from anchor_rational import F,spec
import guard_affine_shift as calc


def plan():
    cuts=list(map(F,('0','.13','.25','.425','.55','.615','.67','.7','.73','.751')))
    assert cuts[0]==0 and cuts[-1]==spec(10)['z']
    for a,b in zip(cuts,cuts[1:]):
        assert a<b
        if a==F('.7'):
            yield F(10),F('10.5'),a,b,F('.012')
            yield F('10.5'),F(12),a,b,F('.016')
        else:
            yield F(10),F(12),a,b,F('.016')


def run():
    print("exact engine",F.__module__,flush=True)
    calc.table()
    count,skips=0,0
    area=F(0)
    for R,end,a,b,width in plan():
        data=calc.sector(R,end,a,b,width,F('.161'))
        count+=data[0]
        skips+=data[1]
        area+=(b-a)*(1/R-1/end)
    assert area==(F(1,10)-F(1,12))*spec(10)['z']
    print("PASS complete affine",count,skips,"area",area)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not use -O')
    run()
