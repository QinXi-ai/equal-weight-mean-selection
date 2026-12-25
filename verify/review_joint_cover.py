"""Account for integer cells covered by a completed four-dimensional guard.

The log structure and exact outer volumes are checked here. Re-run the guard
to verify the underlying box inequalities.
"""
from ast import literal_eval
from csv import writer
from fractions import Fraction as F
from pathlib import Path
from re import sub
from sys import argv
from review_band5_cover import rows


def record(path,band):
    lines=Path(path).read_text(encoding='utf-8-sig').splitlines()
    assert not any('FAIL' in l or 'Traceback' in l or 'Error' in l for l in lines)
    def one(prefix):
        hits=[l for l in lines if l.startswith(prefix)]
        assert len(hits)==1,(path,prefix,len(hits))
        return hits[0]
    assert int(one('joint subdivision with signed shift ').split()[-1].removeprefix('R'))==band
    one('PASS preliminary ')
    one('signed checks ')
    begin=one('BEGIN axis ').split()
    end=one('END axis ').split()
    r,s,x,z,width,cut,fall=map(F,begin[2:9])
    assert begin[2:10]==end[2:10] and end[10:12]==['passed','True']
    assert begin[9]=='polymean' and width>0 and cut>0 and 0<=fall<1
    assert band<=r<s<=band+1
    left,right,fee=(F('.787'),F('.856'),F('.625')) if band==5 else (F('.764'),F('.819'),F('.503'))
    assert left<=x<z<=right and cut>=F('.16')
    if 'integer-sector Bernstein restriction' in lines:
        count,raw=one('integer pairs ').removeprefix('integer pairs ').split(' ',1)
        pairs=literal_eval(raw)
        expected=[(d,n) for d in range(band**3,(band+1)**3+1) if r**3<=d<=s**3
                  for n in range(1,d+1) if x**3<=F(d*d,n**3)<=z**3]
        assert len(pairs)==int(count) and pairs==expected and expected
        one('finite profile rows ')
    assert cut**2*(1-fee*fall)>=F('.16')**2*(1-fee/4)
    if band==5:assert cut*(1-fee*fall)>=F('.16')*(1-fee/4)
    water=one('PASS profile ').split()
    assert water[2:7]==begin[2:7] and water[7::2]==['leaves','excluded','depth','volume']
    n0,np,d0=map(int,water[8:-1:2])
    assert 0<=np<n0 and d0<=57 and F(water[-1])==2*(1/r-1/s)*(z-x)
    region=one('region ').removeprefix('region ')
    region=sub(r'(?:mpq|Fraction)\((-?\d+),\s*(\d+)\)',r'"\1/\2"',region)
    lo,hi,yl,yh,ml,mh,cl,ch=map(F,literal_eval(region))
    assert lo==yl==ml==0 and mh==1 and 0<cl<ch<=1 and 0<yh<=fee
    assert 0<hi<=F('10.5')
    proof=one('PASS joint axis verification ').split()
    assert proof[4::2]==['leaves','excluded','depth','volume']
    n,skip,d=map(int,proof[5:-1:2])
    assert 0<=skip<n and 0<=d<=64 and F(proof[-1])==hi*yh*(ch-cl)
    pre,post=[literal_eval(l.removeprefix('outward millionths ')) for l in lines
              if l.startswith('outward millionths ')]
    assert all(type(v) is int for v in list(pre.values())+list(post.values()))
    assert pre['scale']==10**6*band
    assert 0<post['ratio']<=10**6 and max(post['X'],post['R'])<=500000
    assert post['anchor']<=10**6 and post['energy']<=10**6
    return (r,s,x,z),(n0,np,d0,n,skip,d,F(proof[-1]),post['ratio'])


def verify(band,base,coverage,output,*logs):
    band=int(band)
    assert band in (5,6) and logs
    initial={(d,j) for d,l,h in rows(base,band) for j in range(l,h+1)}
    for d,l,h in rows(coverage,band):
        initial-={(k,j) for k,j in initial if d==k and l<=j and (h is None or j<=h)}
    print('input',band,base,coverage,len(initial))
    proved=set()
    for path in logs:
        (r,s,x,z),meta=record(path,band)
        cells={(d,n) for d,n in initial if r**3<=d<=s**3 and (x*n)**3<=d*d<=(z*n)**3}
        print('source',path,r,s,x,z,'cells',len(cells),'new',len(cells-proved),*meta)
        proved|=cells
    left=initial-proved
    assert proved|left==initial and not proved&left
    print('PASS integer check initial',len(initial),'proved',len(proved),'residual',len(left))
    if output!='-':
        compact=[]
        for d,n in sorted(proved):
            if compact and compact[-1][0]==d and compact[-1][2]+1==n:
                compact[-1][2]=n
            else:compact.append([d,n,n])
        assert proved=={(d,n) for d,l,h in compact for n in range(l,h+1)}
        with open(output,'x',encoding='utf-8',newline='') as out:
            w=writer(out)
            w.writerow(['d','lo','hi_empty_means_infinity'])
            w.writerows(compact)
        print('saved',output,'segments',len(compact))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    verify(*argv[1:])
