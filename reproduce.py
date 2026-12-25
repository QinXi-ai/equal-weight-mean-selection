"""Replay the proofs of equal-weight mean selection in a clean extraction.

The example and quick modes work without verify/laws/. Full recomputes all
families unless --only is used. Integrity only checks files against SHA256SUMS.
Run python -B reproduce.py --help or see README.md.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
VERIFY = ROOT / 'verify'
FAMILIES = ('formula', 'base', 'bridge', 'geometry', 'bands', 'high', 'projection', 'index')
PIN = {
    'ledger_v21.json': '925b4626bd521208aa83f2c86079b284ec18226767591772af50f67526a421a8',
    'table_index_v21.csv': '648546ead235fa0dc661872b2ca499346728e65461a1ab0a110b5a2a15dc1edb',
    'shm_baseline_full1.jsonl': '5c15672d2c4789a6541991c9cad6cebd8bb9e567ae2d600683de68f487f82186',
    'finite_bridge_evidence_1.zip': 'fa798c464475fad26b673f1551a040df9407a2fe889964ece8397541947f600e',
    'universal_geom_replay2.log': '91f12e7ad0aa6cbadc8fcc78abba987a48614c09312e42ea28a5da434a78db35',
}


def digest(path):
    with path.open('rb') as src:
        return hashlib.file_digest(src, 'sha256').hexdigest()


def require_inputs(args):
    """Fail early if a selected computation needs omitted reader-copy weights."""
    if args.mode in ('quick', 'example') or args.reader:
        return
    chosen = args.only or FAMILIES
    entire = args.mode == 'integrity'
    need_base = 'base' in chosen
    need_projection = 'projection' in chosen and args.mode == 'full'
    if not (entire or need_base or need_projection):
        return
    refs = {f'projected_cert{i}.json' for i in (args.batches or range(1, 22))}
    with (VERIFY / 'weights.csv').open(encoding='ascii', newline='') as source:
        for row in csv.DictReader(source):
            needed = entire or need_base and row['role'] in ('small', 'baseline')
            needed |= need_projection and row['role'] == 'projected' and row['reference'] in refs
            if needed and not (VERIFY / 'laws' / row['name']).is_file():
                tip = 'For the public package, run python -B reproduce.py integrity --reader.'
                if args.batches:
                    tip = 'This edition includes --batches 8. Other selections require additional weights, including --batches ' + ' '.join(map(str, args.batches)) + '.'
                raise SystemExit(f"Missing a required file in verify/laws/: {row['name']}\n{tip}\n"
                                 'The reader package supports example, quick and full --only projection --batches 8.')


def integrity(reader=False):
    listed = set()
    law_hashes = {}
    total = 0
    with (ROOT / 'SHA256SUMS').open(encoding='utf-8') as manifest:
        for line in manifest:
            h, name = line.rstrip('\n').split('  ', 1)
            path = PurePosixPath(name)
            assert not path.is_absolute() and '..' not in path.parts and path.as_posix() == name
            assert name not in listed and name != 'SHA256SUMS' and re.fullmatch(r'[0-9a-f]{64}', h)
            p = ROOT / path
            assert p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(ROOT), name
            assert digest(p) == h, name
            if name.startswith('verify/laws/'):
                law_hashes[name] = (h, p.stat().st_size)
            listed.add(name)
            total += p.stat().st_size
            if len(listed) % 500 == 0:
                print('checked', len(listed), 'files,', total, 'bytes', flush=True)
    expected = {'reproduce.py', 'answer.py', 'unpack.py', 'lookup.html', 'paper/main.tex',
                'guide/reader-zh.pdf', 'verify/weights.csv', 'README.md', 'PROOF_GUIDE.md',
                'guide/mathematical-notes-zh.pdf', 'tools/typeset_notes.py', 'tools/notes-header.tex',
                'tools/chapters.tsv', 'tools/build_lookup.py', 'tools/lookup.in.html', 'tools/check_answers.py',
                'NOTES_ZH.md', 'VERIFICATION.md', 'LICENSE.md'}
    assert listed.issuperset(expected)
    inputs = {k for k in listed if k.startswith('verify/laws/')}
    with (VERIFY / 'weights.csv').open(encoding='ascii', newline='') as f:
        weights = {'verify/laws/'+row['name']: row for row in csv.DictReader(f)}
    assert len(weights)==5537
    assert all((weights[k]['sha256'], int(weights[k]['bytes']))==value
               for k,value in law_hashes.items())
    if reader:
        assert 'reader.zip' not in listed, 'Use integrity without --reader for the complete package.'
        refs = {w['reference'] for k,w in weights.items()
                if k in inputs and w['role']=='projected'}
        assert refs, 'No projected batch in this reader copy.'
        assert inputs == {k for k,w in weights.items() if w['role']=='small' or
                          (w['role']=='projected' and w['reference'] in refs)}, 'Incomplete reader batches.'
        print('Reader copy only. Includes', *sorted(refs))
    else:
        assert inputs == set(weights) and 'reader.zip' in listed
    names = set()
    for folder, dirs, files in os.walk(ROOT):
        if Path(folder) == ROOT and '.git' in dirs:
            dirs.remove('.git')
        dirs[:] = [d for d in dirs if d != '__pycache__']
        for name in files:
            key = (Path(folder) / name).relative_to(ROOT).as_posix()
            if key not in ('.git', 'SHA256SUMS'):
                names.add(key)
    assert names == listed, (
        'Run integrity in a clean clone or archive extraction. Move any new output files elsewhere.')
    print('PASS hashes and inventory', len(listed), 'files,', total, 'bytes (excluding SHA256SUMS)')
    print('This confirms byte integrity only. It does not verify mathematical claims.')


def pins(chosen):
    for name, h in PIN.items():
        assert digest(VERIFY / name) == h, name
    ledger = json.loads((VERIFY / 'ledger_v21.json').read_bytes())
    assert ledger['version'] == 21 and ledger['gaps'] == ledger['threshold_gaps'] == []
    if 'bridge' in chosen:
        for name, key in (('finite_bridge_evidence_1.zip', 'evidence.json'),
                          ('finite_bridge_replay_bundle_2.zip', 'manifest.json')):
            with ZipFile(VERIFY / name) as archive:
                spec = json.loads(archive.read(key))
                for f, h in spec.get('files', spec).items():
                    assert Path(f).name == f
                    assert hashlib.sha256(archive.read(f)).hexdigest() == h == digest(VERIFY / f), f
    print('PASS primary records and selected package bindings', flush=True)


def run(*args, target=None):
    start = monotonic()
    print('BEGIN', *args, flush=True)
    cmd = [sys.executable, '-B', '-u', *map(str, args)]
    if target is None:
        subprocess.run(cmd, check=True, cwd=VERIFY)
    else:
        with target.open('xb') as out:
            subprocess.run(cmd, check=True, cwd=VERIFY, stdout=out)
    print('OK', args[0], round(monotonic()-start, 2), 's', flush=True)


def example():
    for script in ('verify_tail94.py', 'verify_lift94.py', 'audit94.py'):
        run('-S', script)
    print('PASS example (d,n)=(9,4): 11011 + 19863 = 30874 grouped laws, F=7/6')


def check(a, tmp):
    chosen = a.only or FAMILIES
    more = a.mode in ('audit', 'full')
    fresh = a.mode == 'full'
    pins(chosen)
    if 'formula' in chosen:
        run('../tools/check_answers.py', *(['--extended'] if more else []))
        for script in ('review_kkt_check', 'guide_checks', 'review_rigidity_check', 'equality_checks',
                       'review_support_check', 'audit_envelope_exact'):
            run(script+'.py')
        run('finite_branch_review_audit.py', *(['--grid', 1000, 216] if more else []))
        if more:
            run('finite_branch_review_water.py')
            for script in ('small', 'low', 'six', 'seven'):
                run('finite_branch_review_'+script+'.py', '--inventory')
    if 'base' in chosen:
        run('check_inventory.py', 'base')
        run('universal_baseline_audit.py')
        if more:
            example()
            run('universal_base3_verify.py')
            run('universal_base3_audit.py')
            run('low_rows_exact.py', 'check')
            run('audit_low_rows.py')
            run('baseline_replay.py', 'check', 'shm_baseline_full1.jsonl')
            run('universal_baseline_profiles.py')
            run('universal_baseline_coefficients.py')
        if fresh:
            run('check_weights.py', 'base', '--jobs', a.jobs)
    if 'bridge' in chosen:
        if more:
            run('finite_bridge_evidence_1.zip', *(['full', a.jobs] if fresh else ['audit']))
        else:
            run('finite_bridge_freeze.py', 'verify', 'finite_bridge_replay_bundle_2.zip',
                'finite_bridge_replay_result_2.log')
        run('finite_bridge_raw_union.py', 'finite_bridge_provenance_48.csv')
    if 'geometry' in chosen:
        run('universal_geom_replay_audit.py', 'universal_geom_replay2.log')
        if more:
            run('guard_two_contrasts.py')
            run('universal_geom_positive_guard.py')
            run('universal_geom_premise_audit.py')
            run('universal_geom_premise_audit.py', '--parameters', '--profiles', '--corners')
        if fresh:
            path = tmp / 'geometry.log'
            run('universal_geom_replay.py', '--jobs', a.jobs, target=path)
            run('universal_geom_replay_audit.py', path)
    if 'bands' in chosen:
        for stem in ('review_centered_bridge', 'review_r7_check', 'review_r8_check', 'review_r9_check'):
            run(stem+'.py', 'replay' if fresh else 'check', stem+'1.json')
        run('review_shift_center.py')
    if 'high' in chosen:
        run('high_repeat.py')
        for script in ('high_domains', 'universal_high_seams', 'universal_high_water_check',
                       'universal_high_small', 'universal_high_small8', 'universal_high_small7'):
            run(script+'.py')
        if more:
            run('universal_high_algebra.py')
            run('universal_high_center_check.py')
        if fresh:
            run('high_repeat.py', '--local', a.jobs)
    if 'projection' in chosen:
        run('check_inventory.py', 'projection')
        run('finite_projected_domain_audit.py', '--batches', *range(1,22))
        run('audit_projected.py')
        if more:
            run('finite_projected_rhs_audit.py')
        if fresh:
            run('check_weights.py', 'projection', '--jobs', a.jobs,
                *(['--batches', *a.batches] if a.batches else []))
    if 'index' in chosen:
        run('table_audit.py', 21, *(['--full'] if more else []))
        run('table_index.py')
        run('../tools/build_lookup.py')
    pins(chosen)


def main():
    if sys.version_info < (3,11):
        raise SystemExit('Use Python 3.11 or later.')
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE', '') not in ('', '0'):
        raise SystemExit('Keep assertions on. Remove -O and unset PYTHONOPTIMIZE.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('example', 'quick', 'integrity', 'audit', 'full'))
    parser.add_argument('--only', nargs='+', choices=FAMILIES, help='restrict quick, audit or full')
    parser.add_argument('--jobs', type=int, default=2, help='workers where supported')
    parser.add_argument('--batches', type=int, nargs='+', help='with full --only projection, e.g. 8')
    parser.add_argument('--reader', action='store_true', help='with integrity, check a reader copy only')
    args = parser.parse_args()
    if not 1 <= args.jobs <= 256:
        parser.error('Choose 1 to 256 workers.')
    if args.reader and args.mode!='integrity':
        parser.error('--reader is for integrity only.')
    if args.only and (args.mode in ('example', 'integrity') or len(args.only)!=len(set(args.only))):
        parser.error('--only takes distinct families for quick, audit or full.')
    if args.batches and (args.only != ['projection'] or args.mode!='full'
                         or len(args.batches)!=len(set(args.batches))
                         or not set(args.batches) <= set(range(1,22))):
        parser.error('Use distinct batches 1 to 21 with full --only projection.')
    os.environ.update(PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1',
                      OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
    require_inputs(args)
    start = monotonic()
    if args.mode == 'example':
        return example()
    if args.mode == 'integrity':
        return integrity(args.reader)
    with TemporaryDirectory(prefix='mean_selection_') as folder:
        check(args, Path(folder))
    print('PASS', args.mode, 'families', *(args.only or FAMILIES),
          'time', round(monotonic()-start, 2), 's')
    if args.mode != 'full':
        print('This mode does not recompute all certificate arithmetic.')
    if args.only:
        print('Restricted run.', 'Weight batches: '+str(args.batches) if args.batches else '')


if __name__ == '__main__':
    main()
