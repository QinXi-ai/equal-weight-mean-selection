"""Additional R7 strips. Join the right endpoints to the all-water part."""
from review_r7_cont_plan import trial,bands,recipe
from sys import argv


def above():
    rows={}
    for item in bands:
        tag,R,S,_=item.split()
        for j,x,z,width,cut,rate in (
                ('4','.30','.38','.013','.175','.10'),
                ('5','.46','.54','.013','.175','.10'),
                ('6','.54','.61','.012','.185','.29'),
                ('7','.61','.68','.011','.185','.29'),
                ('8','.74','.78','.009','.185','.29'),
                ('9','.78','.81','.009','.185','.29')):
            rows[tag+j]=[R,S,x,z,width,cut,rate]
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    recipe('shm_r7_cont2',above())
