"""Standard-library replay. A budget is announced only after every required check passes."""
import argparse
import sys
import time
import gc
import audit94
import verify_tail94,verify_lift94,verify_reg4,verify_infinite4
import scalar,preceding,regular5,regular6,regular78
import regular9, positive_tail, nested
import cluster,two_choices,hypergeom,hyperedge,linear_remainder,audit_identities
import proof_catalog as catalog
import audit_sorted_blocks
import projection_guard, audit_projections
import integer_guard, audit_integer
import coupled_layers
import audit_fixed_size, audit_activation
import audit_rank_one, audit_precision
import audit_moment_flow
import audit_total_slice
import audit_pair_cap
import audit_weighted_cap, audit_energy_clique
import two_cliques, clique_layers
import exceptional
import audit_graded
import audit_slots
import two_sizes, guard_sizes, audit_sizes
from fractions import Fraction as F
from certificate import read_cell,read_inf
from unbounded import cleared
from universal import basic

ONSET=catalog.ONSET
def boundaries(n):
    T=ONSET[n]
    early=set(preceding.TABLE[n])
    layers={d for k,d in nested.TABLE if k==n and d<T}
    segments={d:catalog.segment(n,d) for d in range(4,T) if d not in early|layers}
    assert all(segments.values())
    assert sorted(early|layers|set(segments))==list(range(4,T))
    for d in early&layers:
        assert preceding.TABLE[n][d][0]==nested.TABLE[n,d][0]
    for d in range(4,T):
        j=(segments[d][2] if d in segments else nested.TABLE[n,d][0]
           if (n,d) in nested.TABLE else preceding.TABLE[n][d][0])
        lo,_=preceding.check_branch(d,n,j)
        assert lo>F(d+1-n,d)
        if d in segments:assert catalog.key_for_cell(n,d)==(segments[d][0],)
        if (d,n) in catalog.finite_rows.TABLE:
            assert catalog.finite_rows.TABLE[d,n][0]==j
            assert catalog.key_for_cell(n,d)==(catalog.finite_rows.params(d,n)[0],)
    # Exact onset from the largest legal adjacent crossing.
    from math import isqrt
    v=[]
    for p in range(2,n):
        w=(n-1)*p*(n-p)
        v.append(n-1+p+isqrt(w)+int(isqrt(w)**2!=w))
    assert max([2*n-1]+v)==T
    if n in (4,5):
        j=n-2
        assert preceding.check_branch(T,n,j)==(F(2,3),F(2,3))
        l=F(j*(T-j),T*(T-1))/F(2,3)
        h=F((j+1)*(T-j-1),T*(T-1))/F(2,3)
        if n==4:
            assert (l,h)==(verify_tail94.L,verify_tail94.R)
        else:
            assert (l,h)==next(regular5.cells())[-1]
    if n==4:return
    if n==9:
        assert nested.specs(n,T)[1]==F(T+1-n,T)
        assert preceding.check_branch(T,n,nested.TABLE[n,T][0])==(F(9,13),)*2
    cells=list(catalog.regular_cells(n))
    N=positive_tail.TABLE[n][0] if n in positive_tail.TABLE else {5:20,6:24,7:32,8:36}[n]
    if n>=10:
        first={10:27,11:23,12:23}[n]
        if n==10:
            assert {d:args[2] for d,args in segments.items()}=={8:1,9:1,10:2}
        assert nested.TABLE[n,T-1][0]=={10:5,11:6,12:7}[n]
        assert {d for k,d in catalog.graded.EDGES if k==n and d<T}==set(range(first,T))
        for d in range(first,N-1):
            handler=catalog.slots if (n,d) in catalog.SLOTS else catalog.graded
            assert catalog.key_for_cell(n,d)==handler.keys(n,d)
        assert catalog.key_for_cell(n,N-1)==(f'n{n}_posinf',)
    assert [args[1] for args in cells]==list(range(T+(n==9),N-1))
    for key,d,n0,b,grid,inner in cells:
        assert n0==n and b==F(d+1-n,d)
    if n in (7,8):assert regular78.INF[n][1:3]==(N,n)
    if n==6:assert regular6.INF[1:3]==(N,n)

def regular(n):
    boundaries(n)
    if n==4:
        verify_tail94.replay()
        verify_lift94.replay()
        verify_reg4.replay()
        verify_infinite4.replay()
    elif n==5:regular5.replay()
    elif n==6:regular6.replay()
    elif n==9:regular9.replay()
    elif n>=10:catalog.verify_keys(catalog.reg_keys(n),set())
    else:regular78.replay(n)
    cleared.cache_clear()
    basic.cache_clear()
    gc.collect()
    print('PASS all regular dimensions and onset',n,ONSET[n],flush=True)
def budget(n):
    if n>=10:
        boundaries(n)
        catalog.verify_keys(catalog.column_keys(n),set())
        print('PASS WHOLE BUDGET',n,flush=True)
        return
    scalar.replay(n)
    for d in range(4,ONSET[n]):
        if (n,d) in nested.TABLE:nested.run(n,d)
        else:read_cell(*preceding.cell(n,d))
    regular(n)
    print('PASS WHOLE BUDGET',n,flush=True)

def analytic(full=True):
    hypergeom.replay()
    hyperedge.replay()
    cluster.tests()
    two_choices.tests()
    linear_remainder.tests()
    audit_identities.tests()
    audit_sorted_blocks.tests()
    coupled_layers.tests()
    audit_fixed_size.tests()
    audit_activation.tests()
    audit_rank_one.tests()
    audit_precision.tests()
    audit_moment_flow.tests()
    audit_total_slice.tests()
    audit_pair_cap.tests()
    audit_weighted_cap.tests()
    audit_energy_clique.tests()
    two_cliques.tests()
    clique_layers.tests()
    exceptional.tests()
    audit_graded.tests()
    audit_slots.tests()
    two_sizes.tests()
    guard_sizes.tests()
    audit_sizes.tests()
    projection_guard.tests()
    integer_guard.tests()
    audit_integer.constants()
    for n in ONSET:boundaries(n)
    if full:
        audit_integer.four_cube()
        audit_integer.second_guard()
        audit_integer.projections()
        audit_projections.tests()
        audit_projections.second_guard()
        audit94.test_tail()
        audit94.test_lift()

def main():
    if not __debug__:raise RuntimeError('Do not use -O or PYTHONOPTIMIZE')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parts',nargs='*',help='quick, analytic, 4..12, regular-9, n9_d26, row-14, fill14_n12, row10_n10_to_12, or plan-14')
    args=parser.parse_args()
    start=time.perf_counter()
    seen=set()
    for part in args.parts or ['analytic','4','5','6','7','8']:
        print('START',part,flush=True)
        if part in ('analytic','quick'):
            analytic(part=='analytic')
            seen.update(('hypergeom','hyperedge'))
        elif part.startswith('regular-'):
            n=int(part.split('-')[1])
            regular(n)
            seen.update(catalog.reg_keys(n))
        elif part.startswith(('row-','plan-')):
            d=int(part.split('-')[1])
            keys=catalog.row_keys(d)
            if part.startswith('plan-'):
                print('Required for d =',d,keys)
                catalog.check_plan(keys)
                print('FILES PRESENT ONLY, no replay requested',flush=True)
            else:
                catalog.verify_keys(keys,seen)
                print('PASS row d',d,'all n>=4, n<=3 via cited theorem',flush=True)
        elif part.startswith(('fill','row','nest','switch','grad','slots','band','hinge')) or part in catalog.SPECIAL or part.endswith(('_inf','_posinf','_scalar')):
            catalog.verify_keys([part],seen)
        elif part.startswith('n') and '_d' in part:
            n,d=map(int,part[1:].split('_d'))
            catalog.verify_keys(catalog.key_for_cell(n,d),seen)
        else:
            n=int(part)
            if n not in ONSET:raise ValueError(part)
            budget(n)
            seen.update(catalog.column_keys(n))
        print('FINISHED',part,'elapsed',round(time.perf_counter()-start,2),flush=True)
if __name__=='__main__':main()
