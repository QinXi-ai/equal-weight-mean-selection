"""Exact replay for the remaining n=4 dimensions below the manuscript's U_4."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import gzip,json
from universal import cases,target

ART=Path(__file__).resolve().parent/'reg4_laws.jsonl.gz'
def tasks():
    for d in range(10,19):
        b=F(d-3,d)
        theta=F(4,d+1)
        grid=(F(0),F(7,10)*theta,theta)if d<=12 else(F(0),theta)
        for L,prof,parts in cases(d,4,b,7,grid):
            yield d,L,prof,parts,target(prof,parts,b,4)

def replay():
    if not __debug__:raise RuntimeError("Run without -O")
    totals=Counter()
    entries=0
    with gzip.open(ART,'rt',encoding='ascii') as f:
        for d,L,prof,r,(A,Y,N) in tasks():
            line=f.readline()
            assert line
            den,pairs=json.loads(line)
            assert type(den)==int and den>0
            assert all(type(i)==type(w)==int and 0<=i<len(A[0]) and w>0 for i,w in pairs)
            for row,y in zip(A,Y):
                assert sum(row[i]*c for i,c in pairs)==den*y,(d,L,prof,r)
            totals[d]+=1
            entries+=sum(i<N for i,w in pairs)
        assert not f.read()
    print('PASS n=4, d=10..18',dict(totals),'total laws',sum(totals.values()),'positive atoms',entries)

if __name__=='__main__':replay()
