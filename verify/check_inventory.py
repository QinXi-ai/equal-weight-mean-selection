"""Rebuild the reference plans and match the two weight inventories.

This check uses the declarations, without reading the large weight files.
"""
import csv
from pathlib import Path
import sys
import check_weights as w

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    family, = sys.argv[1:]
    assert family in ('base', 'projection')
    role = 'baseline' if family == 'base' else 'projected'
    with (w.ROOT/'weights.csv').open(encoding='ascii', newline='') as f:
        data = list(csv.DictReader(f))
    assert len(set(x['name'] for x in data)) == len(data) == 5537
    assert sum(int(x['bytes']) for x in data) == 36764033293
    assert {x['role'] for x in data} == {'baseline','projected','small'}
    assert sum(x['role']=='small' for x in data) == 3
    assert all(Path(x['name']).name==x['name'] for x in data)
    listed = {'laws/'+x['name']:(int(x['bytes']),x['sha256']) for x in data if x['role']==role}
    records = w.baseline_records() if family=='base' else w.projected_records()
    planned = {x[0]:(x[1],x[2]) for x in records.values()}
    assert len(planned)==len(records)
    assert listed=={p:r for p,r in planned.items() if p.startswith('laws/')}
    assert len(planned)-len(listed) == (6 if family=='base' else 0)
    print('PASS declared plans', family, len(records), 'weight files,', sum(x[0] for x in planned.values()), 'bytes')
