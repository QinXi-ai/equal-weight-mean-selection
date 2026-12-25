"""Check the high-dimensional reference outputs or recompute the 33 rational jobs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PIN = 'high_fraction1.json'


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def normalized(raw):
    lines = raw.decode('utf-8-sig').splitlines()
    assert lines and any(x.startswith('PASS ') for x in lines)
    for position, line in enumerate(lines):
        assert not any(t in line for t in ('FAIL', 'Traceback', 'AssertionError')), line
        tail = 'review_signs_128_v1.jsonl sizes 128 atoms 4151 largest n 128'
        if line.endswith(tail):
            assert line.startswith('PASS ')
            lines[position] = 'PASS ' + tail
    return sha256(('\n'.join(lines)+'\n').encode('utf-8')).hexdigest()


def plan():
    record = json.loads(Path(PIN).read_bytes())
    listing = json.loads(Path('shm_high1.json').read_bytes())
    sources = record['sources']
    assert len(sources) == 34 and len(record['jobs']) == 33
    assert set(sources) == {'high_repeat.py', 'shm_high1.json', *listing['files']}
    assert all(digest(k) == h for k, h in sources.items())
    for (out, cmd), item in zip(listing['jobs'], record['jobs'], strict=True):
        assert cmd[0] == '-S' and cmd[1] in sources
        assert item['output'] == out and item['cmd'] == cmd
        assert item['reference'] == digest(out)
        assert normalized(Path(out).read_bytes()) == item['normalized']
    return record


def execute(index):
    spec = json.loads(Path(PIN).read_bytes())
    item = spec['jobs'][index]
    assert all(digest(k) == h for k,h in spec['sources'].items())
    env = dict(os.environ, COLT_FRACTION='1', PYTHONUTF8='1')
    env.pop('PYTHONPATH', None)
    result = subprocess.run([sys.executable, '-B', '-u', *item['cmd']], capture_output=True, env=env)
    if result.returncode or result.stderr:
        raise RuntimeError((index, result.returncode, result.stderr[-1200:], result.stdout[-800:]))
    assert all(digest(k) == h for k,h in spec['sources'].items())
    assert normalized(result.stdout) == item['normalized'], (index, item['cmd'], result.stdout[-1200:])
    print('PASS high-dimensional job', index, item['normalized'], flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    os.chdir(ROOT)
    parser = argparse.ArgumentParser(description=__doc__)
    choice=parser.add_mutually_exclusive_group()
    choice.add_argument('--child', type=int)
    choice.add_argument('--local', type=int, metavar='WORKERS')
    args = parser.parse_args()
    manifest = plan()
    print('PASS 33 reference outputs and exact inputs', flush=True)
    if args.child is not None:
        assert 0 <= args.child < 33
        return execute(args.child)
    if args.local is not None:
        assert args.local >= 1
        with ThreadPoolExecutor(max_workers=args.local) as pool:
            list(pool.map(execute, range(len(manifest['jobs']))))
        print('PASS 33 fresh rational computations', flush=True)


if __name__ == '__main__':
    main()
