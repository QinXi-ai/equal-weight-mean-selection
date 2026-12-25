"""Integer replay for complete rows, columns or individual certificate sets.

This entry point reads the original compressed integers. It only imports the
standard library and local verifier modules. No log is read. A completed
manifest records digests of the files actually verified for this run.
"""
import argparse
from fractions import Fraction as F
import gc
import json
from pathlib import Path
from time import perf_counter
import platform
import re
import proof_catalog as cat
import verify_all as full
import fast_low
import sparse_replay as sparse
from inventory import digest


def run(key):
    if key.endswith('_posinf'):
        from positive_fast import run as diff
        return diff(int(key[1:-7]))
    if key.startswith('nest'):
        num,dim,tag=key[4:].split('_')
        n,d=int(num),int(dim[1:])
        assert key in cat.nested.keys(n,d)
        if tag=='multi':return sparse.nested_multi(n,d)
        return fast_low.layers(n,d,only=(tag,))
    if key.startswith('row'):
        d,tail=key[3:].split('_n')
        n=int(tail.split('_')[0])
        d=int(d)
        args=cat.rows.settings(d,n)
        assert args[0]==key
        if len(args[-1])==2:return fast_low.segment(d,n)
        from two_centers import profiles_two
        cat.rows.check_parameters(*args)
        _,_,j,_,_,bs,g,inner=args
        return fast_low.run(key,min(n,d),cat.rows.poly(d,j,bs),lambda:profiles_two(d,g,inner))
    if key.startswith('fill'):
        d,n=map(int,key[4:].split('_n'))
        assert cat.finite_rows.params(d,n)[0]==key
        return fast_low.fill(d,n)
    if re.fullmatch('n[0-9]+_d[0-9]+',key):
        n,d=map(int,key[1:].split('_d'))
        if d in cat.preceding.TABLE.get(n,{}):
            args=cat.preceding.cell(n,d)
        else:
            args=next(a for a in cat.regular_cells(n) if a[0]==key)
        assert args[0:3]==(key,d,n)
        return sparse.read_cell(*args)
    return cat.one(key)


def plan(spec):
    if spec.startswith('row-'):return cat.row_keys(int(spec[4:]))
    if spec.startswith(('regular-','column-')):
        n=int(spec.split('-')[1])
        full.boundaries(n)
        return cat.reg_keys(n) if spec.startswith('regular-') else cat.column_keys(n)
    if spec.startswith('cell-'):
        d,n=map(int,spec.split('-')[1:])
        return cat.key_for_cell(n,d)
    raise ValueError(spec)


def main():
    if not __debug__:raise RuntimeError('Do not use -O or PYTHONOPTIMIZE')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('targets',nargs='+',help='row-D, column-N, regular-N, or cell-D-N')
    parser.add_argument('--manifest',type=Path)
    args=parser.parse_args()
    if args.manifest and args.manifest.exists():raise FileExistsError(args.manifest)
    groups={spec:plan(spec)for spec in args.targets}
    if any(key.startswith('fill')for seq in groups.values()for key in seq):
        groups={k:tuple(dict.fromkeys(('hypergeom','hyperedge')+tuple(seq)))for k,seq in groups.items()}
    for keys in groups.values():cat.check_plan(keys)
    started=perf_counter()
    seen={}
    sparse.self_test()
    fast_low.self_test()
    for group,keys in groups.items():
        print('BEGIN',group,len(keys),'certificates',flush=True)
        for key in keys:
            if key in seen:continue
            p=cat.file(key)
            s=p.stat()
            stat=run(key)
            h=digest(p)
            q=p.stat()
            assert (s.st_size,s.st_mtime_ns)==(q.st_size,q.st_mtime_ns)
            seen[key]=dict(bytes=q.st_size,sha256=h,file=p.relative_to(cat.HERE).as_posix(),
                           laws=stat if type(stat)==int else None)
            cat.rows.matrix.cache_clear()
            full.basic.cache_clear()
            full.cleared.cache_clear()
            gc.collect()
        print('PASS requested coverage',group,'keys',len(keys),
              'cumulative seconds',round(perf_counter()-started,2),flush=True)
    if args.manifest:
        script_hashes={p.name:digest(p)for p in sorted(cat.HERE.glob('*.py'))}
        with args.manifest.open('x',encoding='utf-8')as f:
            json.dump(dict(python=platform.python_version(),groups=groups,files=seen,
                           scripts_at_completion=script_hashes),f,indent=1)
            f.write('\n')
    print('PASS all requested groups',list(groups),'distinct certificates',len(seen),flush=True)


if __name__=='__main__':main()
