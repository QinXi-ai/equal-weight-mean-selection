"""Read the full proof archive without extracting 36.8 GB.

Extract this one script from the ZIP first. It uses the standard library.

    python -B unpack.py FILE.zip --to reader
    python -B unpack.py FILE.zip --to reader2 --batches 8 10
    python -B unpack.py FILE.zip --check

The first command copies the contents of the lightweight edition from
the full ZIP, including three small base files and projection batch 8. The
second selects particular projection batches. --check streams all entries,
verifying the complete inventory, ZIP CRCs and SHA-256 manifest in place.
For the smaller reader.zip, extract it normally, then run
    python -B reproduce.py integrity --reader
There is no network access. No code inside the archive is executed.
"""
import argparse
import csv
from hashlib import sha256
import io
from pathlib import Path, PurePosixPath
import re
import stat
import sys
from zipfile import ZipFile

PREFIX = 'mean-selection-v3/'
LAWS = 'verify/laws/'


def require(ok, detail):
    if not ok:
        raise ValueError('Unexpected archive content: ' + str(detail))


def inspect_zip(z):
    entries = {}
    names = set()
    for item in z.infolist():
        name = item.filename
        require(name.startswith(PREFIX), name)
        key = name[len(PREFIX):]
        path = PurePosixPath(key)
        require(key and not item.is_dir() and not (item.flag_bits & 1), name)
        require(re.fullmatch(r'[A-Za-z0-9_+./-]+', key) and not path.is_absolute()
                and path.as_posix() == key and '..' not in path.parts, name)
        require(not any(p.endswith('.') or re.fullmatch(
                r'CON|AUX|PRN|NUL|(?:COM|LPT)[0-9]', p.split('.')[0].upper()) for p in path.parts), name)
        require(stat.S_IFMT(item.external_attr >> 16) in (0, stat.S_IFREG), name)
        require(key.casefold() not in names and item.file_size < 2**31, name)
        names.add(key.casefold())
        entries[key] = item
    require('SHA256SUMS' in entries and entries['SHA256SUMS'].file_size <= 2**21, 'SHA256SUMS')
    manifest = z.read(entries['SHA256SUMS'])
    hashes = {}
    for row in manifest.decode('ascii').splitlines():
        digest, key = row.split('  ', 1)
        require(re.fullmatch(r'[a-f0-9]{64}', digest) and key not in hashes, key)
        hashes[key] = digest
    require('SHA256SUMS' not in hashes and set(entries) == set(hashes) | {'SHA256SUMS'}, 'inventory')
    require({'reader.zip','answer.py','reproduce.py','unpack.py','lookup.html','README.md','paper/main.tex',
             'guide/reader-zh.pdf','verify/weights.csv','PROOF_GUIDE.md','VERIFICATION.md',
             'guide/mathematical-notes-zh.pdf','tools/typeset_notes.py','tools/notes-header.tex',
             'tools/chapters.tsv','tools/build_lookup.py','tools/lookup.in.html','tools/check_answers.py',
             'NOTES_ZH.md','LICENSE.md'} <= set(hashes), 'required files')
    hashes['SHA256SUMS'] = sha256(manifest).hexdigest()
    table = z.read(entries['verify/weights.csv'])
    require(sha256(table).hexdigest() == hashes['verify/weights.csv'], 'weights.csv')
    weights = {}
    for x in csv.DictReader(io.StringIO(table.decode('ascii'))):
        k = LAWS + x['name']
        require(k not in weights and k in entries and x['sha256'] == hashes[k], k)
        require(entries[k].file_size == int(x['bytes']), k)
        weights[k] = x
    require(set(weights) == {k for k in entries if k.startswith(LAWS)}, 'law names')
    require(len(weights) == 5537 and sum(entries[k].file_size for k in weights) == 36764033293,
            'law totals')
    return entries, hashes, weights


def process(source, dest=None, batches=(8,), full=False):
    with ZipFile(source) as z:
        entries, hashes, weights = inspect_zip(z)
        chosen = set(entries)
        subset = dest is not None and not full
        if subset:
            refs = {f'projected_cert{i}.json' for i in batches}
            chosen = {k for k in entries if k not in weights or weights[k]['role'] == 'small'
                      or weights[k]['reference'] in refs}
            chosen.remove('reader.zip')
            chosen.remove('SHA256SUMS')
            picked = [weights[k] for k in chosen if k in weights]
            require(sum(row['role']=='small' for row in picked) == 3, 'small inputs')
            require({row['reference'] for row in picked if row['role']=='projected'} == refs, 'batches')
            manifest = ''.join(f"{hashes[key]}  {key}\n" for key in sorted(chosen)).encode('ascii')
        size = sum(entries[k].file_size for k in chosen)
        print('Checking' if dest is None else 'Extracting and checking',
              len(chosen), 'files,', size, 'bytes', flush=True)
        if dest is not None:
            dest = Path(dest)
            dest.mkdir(parents=False, exist_ok=False)
            dest = dest.resolve(strict=True)
        checked = 0
        for k, item in entries.items():
            if k not in chosen:
                continue
            out = None
            if dest is not None:
                path = dest / k
                path.parent.mkdir(parents=True, exist_ok=True)
                require(path.resolve().is_relative_to(dest), k)
                out = path.open('xb')
            h = sha256()
            try:
                with z.open(item) as stream:
                    while block := stream.read(2**20):
                        h.update(block)
                        if out:
                            out.write(block)
            finally:
                if out:
                    out.close()
            require(h.hexdigest() == hashes[k], k)
            checked += 1
            if checked % 500 == 0:
                print('Checked', checked, 'of', len(chosen), flush=True)
        require(checked == len(chosen), 'incomplete')
        if subset:
            # The inventory in a reader copy covers exactly the files extracted.
            with (dest / 'SHA256SUMS').open('xb') as stream:
                stream.write(manifest)
            checked += 1
            size += len(manifest)
            print('Reader copy only. The manifest covers this subset.')
        print('PASS', checked, 'files,', size, 'bytes including SHA256SUMS')
        print('Manifest SHA-256', sha256(manifest).hexdigest() if subset else hashes['SHA256SUMS'])
        print('These are file checks. Use reproduce.py for mathematical verification.')


def main():
    if sys.version_info < (3,11):
        raise SystemExit('Use Python 3.11 or later.')
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument('archive', type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--to', type=Path, help='create this new directory for the selected files')
    mode.add_argument('--check', action='store_true', help='read every file without extracting')
    select = cli.add_mutually_exclusive_group()
    select.add_argument('--full', action='store_true', help='extract every file')
    select.add_argument('--batches', type=int, nargs='+', choices=range(1,22), metavar='BATCH',
                        help='choose batches 1 through 21 for a reader copy (default 8)')
    args = cli.parse_args()
    if args.check and (args.batches or args.full):
        cli.error('--check always checks every file and does not extract.')
    if args.batches and len(set(args.batches))!=len(args.batches):
        cli.error('Specify each requested batch only once.')
    if args.to and (args.to.exists() or args.to.is_symlink()):
        cli.error('--to requires a new path. Existing directories are never overwritten.')
    process(args.archive, args.to, args.batches or (8,), args.full)


if __name__ == '__main__':
    main()
