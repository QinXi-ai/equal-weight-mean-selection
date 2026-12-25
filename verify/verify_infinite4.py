"""Proof by forward differences for n=4 and all d>=13, independent of the manuscript bound."""
from unbounded import *
from pathlib import Path
import gzip,json
ART=Path(__file__).resolve().parent/'infinite4_laws.jsonl.gz'
def tasks():
    for L in range(1,8):
        for r in partitions(7,L):
            for base,can in cover(14,L,4):
                for j,A,Y,N in coeff(base,can,r,4):
                    yield L,r,base,can,j,A,Y,N

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    totals=Counter()
    entries=0
    with gzip.open(ART,'rt',encoding='ascii') as f:
        for L,r,base,can,j,A,Y,N in tasks():
            line=f.readline()
            assert line
            den,pairs=json.loads(line)
            assert type(den)==int and den>0
            assert all(type(i)==type(w)==int and 0<=i<len(A[0]) and w>0 for i,w in pairs)
            for row,y in zip(A,Y):
                assert sum(row[i]*c for i,c in pairs)==den*y,(L,r,base,can,j)
            totals[L]+=1
            entries+=sum(i<N for i,w in pairs)
        assert not f.read()
    print('PASS n=4 forward differences m>=14',dict(totals),'coefficient laws',sum(totals.values()),'positive atoms',entries)
if __name__=='__main__':replay()
