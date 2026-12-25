"""Verify the complete per-job return logs against one or more bridge manifests.

Examples:
  python -B review_bridge_receipts.py review_band4_bridge1.json
  python -B review_bridge_receipts.py review_band4_bridge1.json review_band67_bridge1.json
Run each bridge with 'replay' for a fresh leaf-by-leaf arithmetic calculation.
"""
from hashlib import sha256
from json import loads
from os import chdir
from pathlib import Path
from re import fullmatch
from subprocess import run
from sys import argv,executable
from review_band4_replay import clean


def inspect(manifest):
    name=Path(manifest)
    match=fullmatch(r'(review_band(?:4|67)_bridge)(\d+)\.json',manifest)
    assert match and name.name==manifest
    root=match[1]
    m=loads(name.read_text(encoding='utf-8'))
    check=run([executable,'-B',root+'.py','check',manifest],capture_output=True,encoding='utf-8')
    if check.returncode or check.stderr:raise ValueError((manifest,check.stdout[-1200:],check.stderr[-1200:]))
    pre=check.stdout.splitlines()
    assert pre[-1]==f"PASS check {manifest} files {len(m['files'])} jobs {len(m['jobs'])}"
    pre[-1]=pre[-1].replace('PASS check ','PASS preflight ',1)
    print('checked',manifest,'sha256',sha256(name.read_bytes()).hexdigest())
    count=0
    for key,(src,cmd) in m['jobs'].items():
        p=Path(root+'_replay_'+key+'.log')
        n=len(clean(Path(src).read_text(encoding='utf-8-sig').splitlines()))
        expected=pre+[f"BEGIN replay {key} python -B -u {' '.join(cmd)}",
                      f'PASS replay {key} stable lines {n}',
                      f'PASS full requested replay 1 {[key]}']
        got=p.read_text(encoding='utf-8-sig').splitlines()
        if got!=expected:
            for j,(a,b) in enumerate(zip(got,expected),1):
                if a!=b:raise ValueError((p.name,j,a,b))
            raise ValueError((p.name,'line count',len(got),len(expected)))
        print('PASS receipt',key,'stable',n,'sha256',sha256(p.read_bytes()).hexdigest())
        count+=n
    print('PASS receipt set',manifest,'jobs',len(m['jobs']),'stable',count)
    return len(m['jobs']),count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    chdir(Path(__file__).resolve().parent)
    assert argv[1:] and len(set(argv[1:]))==len(argv[1:])
    rows=[inspect(m) for m in argv[1:]]
    print('PASS receipts',len(rows),'manifests',sum(a for a,b in rows),'jobs',sum(b for a,b in rows),'stable lines')
