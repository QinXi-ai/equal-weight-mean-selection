"""Lower R7 rectangles, with the R7 tail argument and one-sided bounds."""
from review_r7_cont_plan import bands,recipe


def lower():
    rows={}
    for item in bands:
        tag,R,S,_=item.split()
        mesh='0 .06 .12 .18 .24 .30'.split()
        for i,(x,z) in enumerate(zip(mesh,mesh[1:])):
            if tag=='d' and i==0:continue
            rows[tag+'l'+str(i)]=[R,S,x,z,'.012','.175','.10']
        if tag in 'ab':
            rows[tag+'l5']=[R,S,'.30','.38','.013','.175','.10']
            rows[tag+'l6']=[R,S,'.38','.46','.014','.175','.10']
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    recipe('shm_r7_cont3',lower(),script='review_r7_low.py')
