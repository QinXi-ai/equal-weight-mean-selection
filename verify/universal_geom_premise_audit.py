"""Supplement universal_geom_replay with its shared scalar prerequisites.

This audit reads the 27 certificates directly.  It recomputes both branch
eligibility and the water split without interval classes.  It reruns only
the 18 switch intervals actually invoked, plus the universal base core.
The optional --parameters recomputes the inverse-theorem scalar guards.
The optional --profiles checks early branch usage and tree entry conditions.
The optional --corners separates the skew correction inside rotate9.
The optional --files lists inputs to all these checks and the replay audit.
These options do not replace the full trees in universal_geom_replay.py.
"""
from argparse import ArgumentParser
from ast import literal_eval
from collections import Counter
from csv import reader
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


COUNTS={'cells1':258,'cells2':145,'center_cells1':91,'frontier1':555,
        'minimum1':1115,'four1':34,'four2':14,'four3':15}
COUNTS.update({'rotate'+str(i):n for i,n in (
    (1,1),(2,4),(3,2),(4,3),(5,2),(6,5),(7,1),(8,1),(9,1),
    (10,1),(11,2),(12,1),(15,3),(17,1),(18,1),(19,1),(22,1),(23,1),(24,1))})
MAIN=('water','capacity','direct','layers','rotate','condition','split-condition',
      'skew','corner','pivot','marked','maximum','dual','refine')


def file(name):
    return Path('universal_geom_'+name+'.csv')


def read(path):
    with path.open(encoding='ascii') as stream:
        rows=reader(stream)
        header=next(rows)
        for line,row in enumerate(rows,2):
            assert len(row)==len(header),(path,line)
            yield line,row


def split(d,n,b):
    # An independent lower bound on b suffices for (39).  Use a fresh
    # 80-bit square-root bound for w, then square the final test exactly.
    theta=min(Q(n,d+1),(1-b)/(1-b/n))
    assert n*b>Q(5,2) and 2*b>1+b/n and 0<theta<Q(1,2)
    assert (d+1)*theta<=n
    v=(1-2*theta)*(1-Q(d,n)*theta)
    lower=Q(isqrt((v.numerator<<160)//v.denominator),1<<80)
    w=theta/(1+lower)
    t=2*w*(1-w)
    assert theta<=t<Q(1,2)
    s=(1-b/n)*(t-theta)/(1-2*t)
    c=(b/n+s*s)/(b*b)
    assert 0<c<1 and max(0,1+s-2*b)**2<=4*b*b*(1-c)


def compare(C,R,H,t):
    # Sign of (C-sqrt(R))/H - t, for H>0.
    delta=C-H*t
    if delta<0:return -1
    return (delta*delta>R)-(delta*delta<R)


def adjacent(d,n,h,tag,m,l,r):
    assert 4<=h<n and 2*h<=d and 2*h-1<=m<=d and h+1<l<r<=m
    if tag=='base':
        assert m in (2*h-1,2*h) and 7<=m<=100 and (l,r)==(m-1,m)
    else:
        assert tag=='switch'
    j=h-1
    D=d-2*h+1
    C=h*(2*n*(d-h)-D)
    R=h*D*(4*n*(d-h)*(n-h)+h*D)
    H=2*j*n
    def sign(t):
        return compare(C,R,H,t)
    # X=d*b.  Check the k0, J and branch inequalities as comparisons
    # against explicit rational X-values, without cutoff() or X_interval().
    assert sign(d+1-n)>=0 and sign(d)<0
    assert sign(Q(d*n,2*n-1))>0 and sign(Q(h*(d-h),j))<0
    assert sign(Q(n*(d-m),m-1))<=0 and sign(Q(n*(d-n),n-1))>=0
    def contact(t):
        return h*((d-h)*t+j)/(d-h+j*t)
    assert sign(contact(l))>=0 and sign(contact(r))<=0
    # A 52-bit downward approximation, certified via direct comparisons.
    grid=1<<52
    b=Q((C*grid-isqrt(R*grid*grid))//(H*d),grid)
    if sign(d*b)<0:b-=Q(1,grid)
    assert sign(d*b)>=0>sign(d*(b+Q(1,grid)))
    split(d,n,b)


def originals(name,keys):
    counters=Counter()
    for line in file(name).with_suffix('.log').read_text(encoding='utf-8-sig').splitlines():
        if not line.startswith('cell '):continue
        _,d,n,h,*tail=line.partition('{')[0].split()
        method,depth=(tail[0],int(tail[1])) if tail else ('four',22)
        keys.remove((int(d),int(n),int(h),method,depth))
        s=Counter(literal_eval(line[line.index('{'):]))
        assert s['nodes']==2*sum(s[k] for k in MAIN)-1
        assert sum(s['y-'+k] for k in MAIN)>=s['refine']
        assert s['depth']<=depth
        assert set(s)<={'nodes','depth','second-high',*MAIN,*('y-'+k for k in MAIN)}
        s.pop('depth')
        counters.update(s)
    assert not keys
    return counters


def audit():
    seen=set()
    core=Counter()
    methods=Counter()
    L=[]
    trees=Counter()
    for name,size in COUNTS.items():
        data=list(read(file(name)))
        assert len(data)==size
        keys=set()
        for line,row in data:
            d,n,h=map(int,row[:3])
            assert d>n>=12 and (d,n) not in seen,(name,line)
            seen.add((d,n))
            if h:
                tag,m,l,r=row[3:]
                m,l,r=int(m),Q(l),Q(r)
                adjacent(d,n,h,tag,m,l,r)
                if tag=='switch':core[(h,m,l,r)]+=1
                else:L.append(m)
                methods[tag]+=1
            else:
                assert 2*n<=d
                split(d,n,Q(d+1-n,d))
                if name.startswith(('four','rotate')):
                    method,depth=('four',22) if name.startswith('four') else (row[3],int(row[4]))
                    keys.add((d,n,h,method,depth))
                elif name=='frontier1':
                    assert row[3:]==['whole','','','']
                    method='whole'
                else:
                    assert name=='minimum1' and len(row)==3
                    method='minimum'
                methods[method]+=1
        if keys:trees.update(originals(name,keys))
    assert len(seen)==2260 and len(L)==476 and len(core)==18 and sum(core.values())==21
    print('independent branch and split tests',len(seen),'dimensions',len({d for d,n in seen}))
    print('recorded methods',dict(methods))
    print('base L',min(L),max(L),'distinct',len(set(L)),'cells',len(L))
    print('original counts (tree consistency only)',dict(trees),flush=True)
    return core


def bridges(needed):
    from finite_bridge_switch import core,TABLE
    from finite_bridge_extension import extended_core
    from finite_bridge_core import verify
    from outward import I
    from guard_two_contrasts import CASES,U
    assert TABLE==CASES and U==Q(7,10)
    print('verified bridge contrast constants',len(TABLE),'rows')
    found=set()
    for source in ('switch','extension'):
        filename='finite_bridge_'+source+'_cores.csv'
        for line,(sh,sm,sl,sr,*extra) in read(Path(filename)):
            key=h,m,l,r=int(sh),int(sm),Q(sl),Q(sr)
            if key not in needed:continue
            assert key not in found
            found.add(key)
            if source=='switch':
                assert len(extra)==1
                value=core(h,m,I.span(l,r))
            else:
                assert extra[0] in ('basic','fine') and len(extra)==2
                value=extended_core(h,m,l,r,extra[0])
            assert value==int(extra[-1]),(filename,line,key,value,extra)
            print('verified',filename,'line',line,'h',h,'m',m,'steps',value,
                  'cells',needed[key],flush=True)
    assert found==set(needed)
    count=sum(verify(region,e) for region in ('terminal','high','cut') for e in (-1,0))
    assert count==19464
    print('PASS distinct switch intervals',len(found),'base guard leaves',count,flush=True)


def parameters():
    # Standard-library rational arithmetic.  The two double-direction
    # tables in the implementation must agree with the actual certificates.
    import universal_geom_centered as centered
    import universal_geom_adaptive as adaptive
    import universal_geom_pair as pair
    from universal_geom_four import ROWS
    from universal_geom_rotate import ExtendedShape
    assert tuple(ExtendedShape.rows[:3])==ROWS and len(ExtendedShape.rows)==5
    assert centered.PARAMS==(Q(7,5),7,Q(9,2),Q(9,5),Q(5,12))
    assert adaptive.PARAMS==(Q(4,3),Q(19,2),5,Q(5,4),Q(3,2),Q(2,5))
    centered.certify()
    adaptive.certify()
    for name,row in zip('ABCDE',ExtendedShape.rows):
        a,b,p,cap,k=(Q(int(x.numerator),int(x.denominator)) for x in row)
        assert pair.CASES[name]==(a,b,5,p,cap,k,4)
        pair.certify(name)
    print('PASS scalar parameter guards centered adaptive A B C D E',flush=True)


def profiles():
    from universal_geom_replay import load,single,Four,METHODS
    from finite_bridge_geometry import Geometry
    from universal_geom_guard import Guard
    from universal_geom_spread import Guard as Spread
    # Count successful internal tests, including tentative subboxes.
    # These are upper bounds on the methods used in the final proofs.
    tests=Counter()
    def track(f):
        def wrapper(*args,**kwargs):
            outcome=f(*args,**kwargs)
            if outcome:tests[f.__name__+'/'+str(outcome)]+=1
            return outcome
        return wrapper
    Geometry.exchange=track(Geometry.exchange)
    Guard.repeat=track(Guard.repeat)
    Spread.spread=track(Spread.spread)
    for name in list(COUNTS)[:4]:
        stats=Counter()
        for row in load(name):
            stats.update(single(name,row))
        print('first checks',name,dict(stats),'probes',dict(tests),flush=True)
        tests.clear()
    entry=Counter()
    fallback=Counter()
    for name in COUNTS:
        if not name.startswith(('four','rotate')):continue
        for d,n,h,method,depth in load(name):
            tree=(Four if method=='four' else METHODS[method])(d,n,h)
            dispatched=[]
            def root(z,stack,depth,limit):
                assert z.top<Q(1,2) and z.s0>0 and len(stack)==1
                dispatched.extend(stack)
                return True
            assert tree.certify(depth=depth,dispatch=root) and len(dispatched)==1
            entry['unique' if tree.stats['second-high'] else 'exchange']+=1
            fallback.update(tree.geometry.stats)
    assert sum(entry.values())==96
    print('tree entry',dict(entry),'geometry probes',dict(fallback),'probes',dict(tests))
    print('PASS early cells and tree entry checks',flush=True)


def corners():
    # Inspect accepted leaves only.  Reject all tentative corner tests
    # if a later corner fails or a refinement is abandoned.
    from universal_geom_rotate import Oblique,Skew
    from universal_geom_replay import load,single
    name='rotate9'
    row,=load(name)
    assert row==(133,31,0,'oblique',26)
    counts=Counter()
    used=[]
    old_skew=Skew.skew
    old_corners=Oblique.corners
    old_refine=Oblique.refine
    def skew(*args,**kwargs):
        ans=old_skew(*args,**kwargs)
        if ans:used.append(True)
        return ans
    def test(*args,**kwargs):
        start=len(used)
        ans=old_corners(*args,**kwargs)
        if ans:counts[len(used)-start]+=1
        del used[start:]
        return ans
    def refine(*args,**kwargs):
        saved=counts.copy()
        ans=old_refine(*args,**kwargs)
        if not ans:
            counts.clear()
            counts.update(saved)
        return ans
    assert 'corners' not in Oblique.__dict__ and 'refine' not in Oblique.__dict__
    Skew.skew=skew
    Oblique.corners=test
    Oblique.refine=refine
    try:
        stats=single(name,row)
    finally:
        Skew.skew=old_skew
        del Oblique.corners
        del Oblique.refine
    recorded=originals(name,{row})
    assert stats['depth']==24
    assert Counter({key:v for key,v in stats.items() if key!='depth'})==recorded
    assert sum(counts.values())==stats['corner']+stats['y-corner']
    assert not used and set(counts)<=set(range(5))
    print('PASS',name,row,'match',stats['nodes'],'nodes',
          sum(counts.values()),'accepted corner leaves')
    print('accepted leaves by count of corners using equation (86)',
          dict(sorted(counts.items())))
    print('corners invoking equation (86)',sum(k*v for k,v in counts.items()),
          'of',4*sum(counts.values()))


def inputs():
    from universal_geom_replay import TABLES,inputs as replay_inputs
    assert COUNTS==TABLES
    paths=replay_inputs()
    paths.extend(Path(name+'.py') for name in (
        'finite_bridge_core','finite_bridge_extension','guard_two_contrasts',
        'universal_geom_positive_guard','universal_geom_premise_audit',
        'universal_geom_replay_audit'))
    paths.extend(file(name).with_suffix('.log') for name in COUNTS
                 if name.startswith(('four','rotate')))
    paths.append(Path('universal_geom_pair3.log'))
    assert len(paths)==len(set(paths))
    missing=[str(path) for path in paths if not path.is_file()]
    assert not missing,missing
    return paths


def main():
    if not __debug__:raise RuntimeError('Run without -O')
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('--parameters',action='store_true')
    cli.add_argument('--profiles',action='store_true')
    cli.add_argument('--corners',action='store_true')
    cli.add_argument('--files',action='store_true')
    args=cli.parse_args()
    if args.files:
        for path in inputs():print(path)
        return
    if args.parameters:parameters()
    if args.profiles:profiles()
    if args.corners:corners()
    if not (args.parameters or args.profiles or args.corners):bridges(audit())


if __name__=='__main__':main()
