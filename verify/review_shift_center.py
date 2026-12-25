"""Check the centered spread and energy comparison including the low-band minima."""
import ast
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path


BASE=Path(__file__).resolve().parent


def low_profiles():
    manifest=json.loads((BASE/'review_centered_bridge1.json').read_text(encoding='utf-8'))
    def read(path):
        data=(BASE/path).read_bytes()
        assert sha256(data).hexdigest()==manifest['files'][path]
        return data.decode('utf-8-sig')
    legacy=json.loads(read('review_band4_bridge1.json'))['jobs']
    records={}
    for key,(path,args) in manifest['jobs'].items():
        if key in ('lower','upper'):continue
        if key.startswith('fixed-'):
            assert 'PASS centered '+key+' stable lines 47' in read(path)
            path=legacy[key][0]
        text=read(path)
        assert 'FAIL' not in text and 'Traceback' not in text
        row,=(r for r in text.splitlines() if "'tcap'" in r)
        values=ast.literal_eval(row[row.index('{'):])
        b,beta,g,t=(values[j] for j in ('b','beta','floorG','tcap'))
        assert all(type(v) is int for v in (b,beta,g,t))
        assert 0<t and 3*t<10**6
        assert 3*(10**6-b)+beta-g<=10**6 and 2*(10**6-b)+beta<10**6
        records[key]=b,beta,g,t
    assert len(records)==23
    for prefix in ('fixed-','R5-','R6-','R7-'):
        subset=[v for name,v in records.items() if name.startswith(prefix)]
        b,beta,g,t=(fn(row[i] for row in subset) for i,fn in enumerate((min,max,min,max)))
        assert 3*(10**6-b)+beta-g<10**6
        print('PASS',prefix,len(subset),'b beta floorG tcap per million',b,beta,g,t)
    b,beta,g,t=(fn(row[i] for row in records.values()) for i,fn in enumerate((min,max,min,max)))
    assert (b,beta,g,t)==(768595,26505,-101484,275895)
    assert 3*(10**6-b)+beta-g==822204
    print('PASS R4-R7',len(records),'maximum tcap per million',t,'combined ratio test',822204)


def identities():
    # Exact polynomial interpolation after clearing denominators. These
    # degree bounds are deliberately larger than the expanded degrees.
    grid=tuple(F(i,31) for i in range(8))
    n=0
    for u,A,b in product(grid,grid[:4],grid[:4]):
        a=(1-3*u)*A-3*u*b
        z=(a+b)*u/(2*(1-2*u))
        R=(1+u)*A/(1-2*u*A)
        diff=(1-2*u)*(1-2*u*A)*((1-2*u)*(1-2*z)*R-(a+2*u*b+2*(1-u)*z))
        assert diff==u*(A*A*(1-u)*(1-3*u)+A*(1-b)*(1-u)**2+
                        2*A*b*u*(1-2*u)+b*u*(2-3*u))
        assert a+b==(1-3*u)*(A+b)
        for q in grid[:4]:
            lhs=(q+3*u*b)*(1-2*z)-(q+2*u*b)*(1-2*u*A)
            rhs=u*b*(1-2*u*A)+(q+3*u*b)*(2*u*A-2*z)
            assert (1-2*u)*(lhs-rhs)==0
            n+=1
    print('PASS two polynomial comparisons, tensor grid size',n)


def comparisons():
    # Additional regressions exercise values where an improved range test
    # may replace R >= 1/2 while the original energy estimate is retained.
    count=large=0
    for u,a,b in product((F(j,100) for j in (1,3,6,9,15,20,28,32)),
                         (F(j,10) for j in range(21)),(F(j,10) for j in range(11))):
        A=(a+3*u*b)/(1-3*u)
        if 2*u*A>=1:continue
        z=(a+b)*u/(2*(1-2*u))
        R=(1+u)*A/(1-2*u*A)
        assert 2*z<1
        assert (a+2*u*b+2*(1-u)*z)/((1-2*u)*(1-2*z))<=R
        for q in (0,a/2,a):
            assert (q+2*u*b)/(1-2*z)<=(q+3*u*b)/(1-2*u*A)
        count+=1
        large+=int(R>=F(1,2))
    assert count>large>0
    print('PASS rational regressions',count,'including old R at least one half',large)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    low_profiles()
    identities()
    comparisons()
