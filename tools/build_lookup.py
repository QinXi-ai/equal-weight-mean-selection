"""Rebuild the offline calculator from the proof index and the chapter register."""
import csv
import hashlib
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
PROOF = HERE.parent
VERIFY = PROOF / 'verify'
CSV = VERIFY / 'table_index_v21.csv'
OUT = PROOF / 'lookup.html'
PIN = '648546ead235fa0dc661872b2ca499346728e65461a1ab0a110b5a2a15dc1edb'
BOOK = 'bee2cf18ec9c4a33ea082e2a0e5fe2fd14523c962b90add1b3f133bd23ada976'


def chapters():
    # Page numbers refer to the distributed PDF. Regenerated copies can reflow.
    pdf = PROOF / 'guide' / 'mathematical-notes-zh.pdf'
    assert hashlib.sha256(pdf.read_bytes()).hexdigest() == BOOK
    md = (PROOF / 'NOTES_ZH.md').read_text(encoding='utf-8')
    ordered = re.findall(r'(?m)^- \[.*?\]\(verify/([\w.-]+\.md)\)$', md)
    expected = [a+format(i,'02d') for a,n in zip('ABCDE',(30,7,14,23,45),strict=True)
                for i in range(1,n+1)]
    notes = {}
    previous = 1
    with (HERE / 'chapters.tsv').open(encoding='utf-8', newline='') as src:
        for row, key, file in zip(csv.DictReader(src, delimiter='\t'), expected, ordered, strict=True):
            assert row['id']==key and row['file']==file and file not in notes
            page = int(row['page'])
            assert previous < page < 630 and row['english'].strip()
            title = (VERIFY / file).read_text(encoding='utf-8').splitlines()[0]
            assert title.startswith('# ')
            notes[file] = [key, page, row['english'], title[2:]]
            previous = page
    assert len(notes) == 119 and set(notes) == {p.name for p in VERIFY.glob('*.md')}
    return notes


def page():
    assert hashlib.sha256(CSV.read_bytes()).hexdigest() == PIN
    paths = []
    ids = {}
    rows = []
    with CSV.open(encoding='utf-8', newline='') as src:
        reader = csv.reader(src)
        next(reader)
        for a,b,l,h,m,file,at,guide in reader:
            key = (m,file,guide)
            if key not in ids:
                assert all(re.fullmatch(r'[a-zA-Z0-9_.-]+',p) and (VERIFY/p).is_file() for p in key[1:])
                ids[key]=len(paths)
                paths.append(key)
            bounds = [int(v or '0') for v in (a,b,l,h)]
            assert min(bounds)>=0 and max(bounds)<2**53
            rows.append(bounds+[ids[key],int(at) if at.isdecimal() else at])
    assert len(rows)==77881
    assert max(y for x in rows for y in x[:2])==27000
    assert max(y for x in rows for y in x[2:4])==8529418
    notes=chapters()
    assert all(guide in notes for _,_,guide in paths)
    data=json.dumps([paths,rows,notes],ensure_ascii=True,separators=(',',':'))
    assert '<' not in data
    source=(HERE/'lookup.in.html').read_text(encoding='utf-8')
    assert source.count('@@DATA@@')==1 and source.count('@@SHA@@')==1
    return source.replace('@@DATA@@',data).replace('@@SHA@@',PIN).encode('utf-8')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled.')
    new=page()
    if sys.argv[1:]==['--write']:
        OUT.write_bytes(new)
    elif sys.argv[1:]:
        raise SystemExit('Use no arguments to check, or --write to regenerate lookup.html.')
    assert OUT.read_bytes()==new
    print('PASS embedded CSV, 77881 disjoint records, 119 bilingual chapters, HTML SHA-256',
          hashlib.sha256(new).hexdigest())
