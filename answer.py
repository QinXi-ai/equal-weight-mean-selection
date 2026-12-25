"""Compute the sharp loss, all winning branches and their population masses.

Examples:
    python -B answer.py 8 4 9 4 26 9 40 14 --locate
    python -B answer.py 40 14 --json --cross-check
    python -B answer.py 9 4 --size 60

Only the standard library is used. The lookup never opens a weight file.
"""
import argparse
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
import sys

VERIFY = Path(__file__).resolve().parent / 'verify'
sys.path.insert(0, str(VERIFY))
import finite_branch_review as binary
import envelope_exact as other


def value_text(a, r, c, sign=-1):
    """Format (a + sign*sqrt(r))/c, reducing the rational case."""
    if not r:
        return str(Fraction(a,c))
    term = isqrt(r)
    if term*term == r:
        return str(Fraction(a+sign*term,c))
    from math import gcd
    # Only simplify cheap common factors. No integer factorization is needed.
    g = gcd(a,c)
    if r % (g*g) == 0:
        a, r, c = a//g, r//(g*g), c//g
    if c<0:
        a, c, sign = -a, -c, -sign
    op = '-' if sign<0 else '+'
    return f'({a} {op} sqrt({r}))/{c}'


def exact_ratio(u,v,a,r,c):
    """Exact (u+v*X)^(-1) for X = (a-sqrt(r))/c, in Q(sqrt(r))."""
    A = c*u+v*a
    if isqrt(r)**2==r:
        return Fraction(c,A-v*isqrt(r)), Fraction(0)
    return Fraction(c*A,A*A-v*v*r), Fraction(c*v,A*A-v*v*r)


def expr(R,S,q):
    """Format R+S*sqrt(q), with rational coefficients R and S."""
    from math import lcm
    if not S:
        return str(R)
    den = lcm(R.denominator,S.denominator)
    return value_text(int(R*den),q*int(S*den)**2,den,1 if S>0 else -1)


def profile(d,n,p,scaled):
    a,q,c=scaled
    if p in (0,1):
        return dict(branch=p, example='two points', masses=[str(1-Fraction(1,2*n)),str(Fraction(1,2*n))],
                    example_size=2*n)
    # Tail mass p/[n(p+X)]. A simplex realization is given in README.md.
    R,S=exact_ratio(p,1,a,q,c)
    R,S=R*p/n,S*p/n
    # rho=(X-p)/(2*d*p-(2*p-1)*(p+X)).
    T,U=exact_ratio(2*d*p-(2*p-1)*p, -(2*p-1),a,q,c)
    rho=((a-p*c)*T-q*U)/c
    rad=((a-p*c)*U-T)/c
    return dict(branch=p, tail_count=d, tail_mass=expr(R,S,q), anchor_mass=expr(1-d*R,-d*S,q),
                rho=expr(rho,rad,q), optimal_distinct_tails=[p-1,p],
                size_multiple=R.denominator if not S else None)


def certificate(d,n):
    import csv
    from table_index import locate
    line, rec = locate(d,n)
    family = rec['method']
    if family in ('unit','base','low','row','column','frontier'):
        section = 'base'
    elif family in ('R8','R7','R6','R5','R4','R9'):
        section = 'bands high'
    elif family=='water' or family.startswith('R'):
        section = 'high'
    else:
        section = family
    cmd = 'python -B reproduce.py full --only '+section
    if family=='projection':
        batch = int(rec['source'].split('.')[0].removeprefix('projected_cert'))
        cmd += ' --batches '+str(batch)
    if section == 'base' or (family == 'projection' and batch != 8):
        cmd = 'python -B reproduce.py quick --only ' + section
    if (d,n)==(9,4):
        cmd = 'python -B reproduce.py example'
    if n==1:
        cmd = 'Analytic: one draw and a two-point witness.'
    note = 'C94_PROOF_ZH.md' if (d,n)==(9,4) else rec['guide']
    with (VERIFY.parent/'tools'/'chapters.tsv').open(encoding='utf8', newline='') as src:
        entry, = (r for r in csv.DictReader(src,delimiter='\t') if r['file']==note)
    return dict(index_line=line, method=family, source=rec['source'],
                location=rec['location'], guide=rec['guide'], check=cmd, derivation=note,
                chapter=entry['id'], reference_page=int(entry['page']), topic=entry['english'])


def size_test(record, size):
    """Return all equality populations of this size in the classified range."""
    if type(size)!=int or size<2:
        raise ValueError('The dataset size must be an integer of at least two.')
    d,n = record['d'],record['n']
    if not record['classification_applies']:
        # Other populations may attain the bound in this range.
        return dict(size=size, scope='example only', two_point_example_fits=(size%(2*n)==0))
    matches = []
    for pop in record['populations']:
        if not pop['size_multiple'] or size%pop['size_multiple']:
            continue
        tail = Fraction(pop['tail_mass'])*size
        anchor = Fraction(pop['anchor_mass'])*size
        assert tail>0 and anchor>0 and tail.denominator==anchor.denominator==1
        assert anchor+d*tail==size
        matches.append(dict(branch=pop['branch'],anchor_copies=int(anchor),copies_per_tail=int(tail)))
    return dict(size=size,scope='all equality cases',attainable=bool(matches),matches=matches)


def solve(d,n,places=12,locate=False,cross_check=False):
    if min(d,n)<1 or type(d)!=int or type(n)!=int:
        raise ValueError('d and n must be positive integers')
    labels=binary.winners(d,n)
    scaled=binary.root(d,n,labels[0])
    a,q,c=scaled
    c*=d*n
    if cross_check:
        alt=other.solve(d,n)
        assert alt.winners==labels and other.compare((a,q,c),alt.value)==0
        assert all(other.compare((a,q,c),other.branch(d,n,j))==0 for j in labels)
    is_rational=isqrt(q)**2==q
    F=(a+c,q,c)
    profiles=[profile(d,n,p,scaled) for p in labels]
    result=dict(d=d,n=n,F=value_text(*F),C=value_text(a,q,c),b=value_text(a,q,c//n),
                F_interval=[other.decimal(x,places) for x in other.enclosure(F,places)],
                winning_indices=list(labels),regular_from_dimension=binary.onset(n)[0] if n>=2 else 1,
                attained_by_multiset=is_rational,classification_applies=(d>=4 and n>=2),
                populations=profiles)
    if locate:
        result['proof']=certificate(d,n)
    return result


def text(record):
    d,n=record['d'],record['n']
    print(f'd = {d}, n = {n}')
    print('  Full loss F =',record['F'])
    print('  Excess C    =',record['C'])
    print('  Count n*C   =',record['b'])
    print('  F lies in ['+', '.join(record['F_interval'])+']')
    print('  Regular simplex first worst at d =',record['regular_from_dimension'])
    if not record['attained_by_multiset']:
        print('  No finite multiset attains the supremum.')
    for pop in record['populations']:
        p=pop['branch']
        if p<=1:
            print('  Example on two points with masses',', '.join(pop['masses']))
            print('  No classification of all maximizing populations in this range.')
            continue
        print(f"  p = {p}: anchor {pop['anchor_mass']}, {d} tails of mass {pop['tail_mass']}, rho = {pop['rho']}")
        if pop['size_multiple']:
            print('    Exactly the positive multiples of',pop['size_multiple'],'realize this population.')
    if 'size_test' in record:
        test = record['size_test']
        print('  Original multiset size N =',test['size'])
        if test['scope']=='example only':
            print('    The two-point example', 'fits.' if test['two_point_example_fits'] else
                  'does not fit. Other examples are not ruled out.')
        elif not test['matches']:
            print('    No multiset of this size attains the worst ratio.')
        else:
            for m in test['matches']:
                print(f"    p = {m['branch']}: anchor x {m['anchor_copies']}, "
                      f"each of the {d} tails x {m['copies_per_tail']}.")
    if 'proof' in record:
        note=record['proof']
        print('  Proof index line',note['index_line'],'in verify/table_index_v21.csv')
        print('    verify/'+note['source'], 'at',note['location'])
        print('    verify/'+note['derivation'])
        print('    guide/mathematical-notes-zh.pdf, page',note['reference_page'],
              '('+note['chapter']+')', note['topic'].replace('–','-'))
        print('    '+note['check'])
        if ' quick --only ' in note['check']:
            print('    Record check only. This edition omits weights needed for a full replay.')


def main():
    if not __debug__:
        raise SystemExit('Run without -O.')
    cli=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument('pairs',type=int,nargs='+',help='one or more pairs d n')
    cli.add_argument('--places',type=int,default=12,help='decimal enclosure precision (0 to 2000)')
    cli.add_argument('--size',type=int,metavar='N',help='test an original multiset size, not the selection budget')
    cli.add_argument('--locate',action='store_true',help='also report the proof source for this pair')
    cli.add_argument('--json',action='store_true',help='print a JSON array')
    cli.add_argument('--cross-check',action='store_true',help='compare with the independent resultant algorithm')
    a=cli.parse_args()
    if len(a.pairs)%2 or min(a.pairs)<1:
        cli.error('Supply one or more pairs of positive integers.')
    if not 0<=a.places<=2000:
        cli.error('Choose 0 to 2000 decimal places.')
    if a.size is not None and a.size<2:
        cli.error('The dataset size must be at least two.')
    results=[solve(d,n,a.places,a.locate,a.cross_check)
             for d,n in zip(a.pairs[::2],a.pairs[1::2],strict=True)]
    if a.size is not None:
        for record in results:
            record['size_test']=size_test(record,a.size)
    if a.json:
        print(json.dumps(results,indent=2))
    else:
        for i,record in enumerate(results):
            if i:print()
            text(record)


if __name__=='__main__':
    main()
