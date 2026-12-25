"""Describe exact coverage, independently of running jobs and their logs.

A plan only enumerates prerequisites. Use verify_all.py to verify the contents.
"""
from math import isqrt
import preceding, rows, finite_rows, regular5, regular6, regular78
import regular9, positive_tail, nested, switch_rows, graded
import slots,band,hinge
from certificate import path, HERE, read_cell, read_inf
import verify_tail94, verify_lift94, verify_reg4, verify_infinite4, hypergeom, hyperedge, scalar

ONSET={4:9,5:12,6:16,7:19,8:23,9:26,10:30,11:34,12:38}
SPECIAL={'tail94':verify_tail94,'lift94':verify_lift94,'reg4':verify_reg4,
         'infinite4':verify_infinite4,'hypergeom':hypergeom,'hyperedge':hyperedge}
INF={5:('n5_inf',20,5,9,(2,)),6:regular6.INF,**regular78.INF}
SLOTS={(13,20),(14,21),*((n,22) for n in range(11,15)),
       *((11,d) for d in range(25,32)),*((12,d) for d in range(25,35)),
       *((n,d) for n,d in nested.TABLE if n>=13 and d>=23)}


def file(key):
    return SPECIAL[key].ART if key in SPECIAL else path(key)


def regular_cells(n):
    if n>=10:return (graded.regular_spec(n,d) for k,d in sorted(graded.REG) if k==n)
    if n==9:return regular9.cells()
    if n==5:return regular5.cells()
    if n==6:return regular6.cells()
    return regular78.cells(n)


def reg_keys(n):
    if n==4:return ('tail94','lift94','reg4','infinite4')
    if n>=10:
        dims=[a[1]for a in regular_cells(n)]
        assert dims==list(range(ONSET[n],positive_tail.TABLE[n][0]-1))
        return tuple(key for d in dims for key in key_for_cell(n,d))+(f'n{n}_posinf',)
    if n==9:
        return nested.keys(n,ONSET[n])+tuple(args[0] for args in regular_cells(n))+('n9_posinf',)
    return tuple(args[0] for args in regular_cells(n))+(INF[n][0],)


def segment(n,d):
    matches=[rows.settings(d,start) for (dim,start),(stop,*_)in rows.TABLE.items()
             if dim==d and start<=n and (not stop or n<=stop)]
    if not matches:return None
    assert len(matches)==1
    args=matches[0]
    assert args[1]==d and args[3]<=n and (args[4]==0 or n<=args[4])
    rows.check_parameters(*args)
    return args


def key_for_cell(n,d):
    if n<=3:raise ValueError('Use the prior analytic results for n<=3')
    if d<=3 and n in ONSET:return (f'n{n}_scalar',)
    if (n,d) in SLOTS:return slots.keys(n,d)
    if (n,d) in graded.REG or (n,d) in graded.EDGES:return graded.keys(n,d)
    if (n,d) in nested.TABLE:return nested.keys(n,d)
    if n in ONSET and d>=ONSET[n]:
        if n==4:
            if d==9:return ('tail94','lift94')
            return ('reg4',)if d<=12 else ('infinite4',)
        if n in positive_tail.TABLE:
            if d>=positive_tail.TABLE[n][0]-1:return (f'n{n}_posinf',)
        elif d>=INF[n][1]-1:return (INF[n][0],)
        return (next(args[0]for args in regular_cells(n)if args[1]==d),)
    if (d,n) in finite_rows.TABLE:return (f'fill{d}_n{n}',)
    if d in preceding.TABLE.get(n,{}):return (f'n{n}_d{d}',)
    for module in (band,hinge,switch_rows):
        for (dim,start),(end,*_) in module.TABLE.items():
            if d==dim and n>=start and (not end or n<=end):return (module.setup(d,start)[0],)
    rec=segment(n,d)
    if rec is not None:return (rec[0],)
    raise ValueError(f'no exact parameters for n={n} d={d}')


def column_keys(n):
    assert n in ONSET
    early=[k for d in range(4,ONSET[n]) for k in key_for_cell(n,d)]
    if n==9:
        assert regular9.ONSET==ONSET[n]
        assert [a[1]for a in regular_cells(n)]==list(range(ONSET[n]+1,positive_tail.TABLE[n][0]-1))
    elif 5<=n<=8:
        assert [a[1]for a in regular_cells(n)]==list(range(ONSET[n],INF[n][1]-1))
    deps=('hypergeom','hyperedge') if any(k.startswith('fill') for k in early) else ()
    return tuple(dict.fromkeys(deps+(f'n{n}_scalar',)+tuple(early)+reg_keys(n)))


def row_keys(d):
    """All budgets from 4 onwards. Budgets 1..3 use cited analytic results."""
    tables=(rows.TABLE,switch_rows.TABLE,band.TABLE,hinge.TABLE)
    assert sum(map(len,tables))==len(set().union(*tables))
    segments=sorted((first,rec[0])for table in tables
                    for (dim,first),rec in table.items()if dim==d)
    if not segments or segments[-1][1]!=0:raise ValueError(f'No final interval for d={d}')
    keys=[]
    next_n=4
    for start,stop in segments:
        assert start>=next_n and (stop==0 or stop>=start)
        for n in range(next_n,start):
            keys.extend(key_for_cell(n,d))
        if (d,start) in band.TABLE:
            keys.append(band.setup(d,start)[0])
        elif (d,start) in hinge.TABLE:
            keys.append(hinge.setup(d,start)[0])
        elif (d,start) in switch_rows.TABLE:
            keys.append(switch_rows.setup(d,start)[0])
        else:
            args=rows.settings(d,start)
            assert args[1]==d and args[3:5]==(start,stop)
            keys.append(args[0])
        next_n=(stop+1)if stop else None
    assert next_n is None
    if any(k.startswith('fill')for k in keys):keys=['hypergeom','hyperedge']+keys
    return tuple(dict.fromkeys(keys))


def one(key):
    if not __debug__:raise RuntimeError('Run without -O')
    if key in SPECIAL:return SPECIAL[key].replay()
    if key.startswith('hinge'):return hinge.one(key)
    if key.startswith('band'):return band.one(key)
    if key.startswith('slots'):return slots.one(key)
    if key.startswith('grad'):return graded.one(key)
    if key.endswith('_posinf'):
        from positive_tail import replay
        return replay(int(key[1:-7]))
    if key.startswith('nest'):
        num,dim,tag=key[4:].split('_')
        n,d=int(num),int(dim[1:])
        assert key in nested.keys(n,d)
        return nested.run(n,d,names=(tag,))
    if key.startswith('fill'):
        d,n=map(int,key[4:].split('_n'))
        assert finite_rows.params(d,n)[0]==key
        return finite_rows.replay(d,n)
    if key.startswith('switch'):
        d,tail=key[6:].split('_n')
        first,stop=tail.split('_to_')
        d,n=int(d),int(first)
        assert switch_rows.setup(d,n)[0]==key
        return switch_rows.run(d,n)
    if key.startswith('row'):
        d,tail=key[3:].split('_n')
        start,end=tail.split('_to_')
        args=rows.settings(int(d),int(start))
        assert args[0]==key
        return rows.replay(*args)
    if key.endswith('_scalar'):return scalar.replay(int(key[1:-7]))
    if key.endswith('_inf'):
        args=INF[int(key[1:-4])]
        assert args[0]==key
        return read_inf(*args)
    n,d=map(int,key[1:].split('_d'))
    if d in preceding.TABLE.get(n,{}):
        return read_cell(*preceding.cell(n,d))
    if n==4:raise ValueError('Use tail94, lift94, reg4 or infinite4')
    return read_cell(*next(args for args in regular_cells(n)if args[0]==key))


def check_plan(keys):
    missing=[str(file(k))for k in keys if not file(k).is_file()]
    if missing:raise FileNotFoundError(', '.join(missing))


def verify_keys(keys,seen):
    check_plan(keys)
    for key in keys:
        if key not in seen:
            one(key)
            seen.add(key)
