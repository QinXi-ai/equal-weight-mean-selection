"""Index unambiguous historical PASS lines, with paths and optional file hashes.

The output is for bookkeeping only. A hash identifies the indexed bytes. The
logs are not signed and no replay is implied. Run verify_all.py for a proof.
"""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import re
import proof_catalog as cat
from certificate import HERE

RULES=[
    (r'^PASS (nest\d+_d\d+_(?:level\d+|face|outer|multi)) laws (\d+) ',None),
    (r'^PASS ((?:n\d+_d\d+|(?:switch|row)\d+_n\d+_to_(?:inf|\d+)|fill\d+_n\d+)) laws (\d+) ',None),
    (r'^PASS unbounded (n\d+_(?:pos)?inf) n \d+ m>= \d+ laws (\d+) ',None),
    (r'^PASS scalar n (\d+) 1<=d<=3 laws (\d+) ','n{}_scalar'),
    (r'^PASS exact grouped laws .*positive atoms \d+', 'tail94'),
    (r'^PASS lift, exact degree \d+ .*total laws (\d+) ','lift94'),
    (r'^PASS n=4, d=10\.\.18 .*total laws (\d+) ','reg4'),
    (r'^PASS n=4 forward differences m>=14 .*coefficient laws (\d+) ','infinite4'),
    (r'^PASS hypergeometric lemma \d+ intervals (\d+) rational laws','hypergeom'),
    (r'^PASS hypergeometric extension \d+ blocks (\d+) rational laws','hyperedge')]


def logged():
    sources={}
    for p in sorted(HERE.glob('*.log'),key=lambda v:v.stat().st_mtime):
        for number,line in enumerate(p.read_text(encoding='utf-8-sig',errors='replace').splitlines(),1):
            if not line.startswith('PASS '):continue
            for pat,kind in RULES:
                m=re.match(pat,line)
                if not m:continue
                if kind is None:key,cnt=m.groups()
                elif kind=='tail94':
                    key=kind
                    hits=re.findall(r"'(?:outer|center)': (\d+)",line)
                    if len(hits)!=2:continue
                    cnt=sum(map(int,hits))
                elif '{}'in kind:
                    tag,cnt=m.groups()
                    key=kind.format(tag)
                else:
                    key=kind
                    cnt=m.group(1)
                if key in sources and int(cnt)!=sources[key][0]:
                    raise ValueError((key,sources[key],line))
                sources[key]=(int(cnt),p.name,number)
                break
    return sources


def digest(p):
    z=sha256()
    with p.open('rb')as f:
        for chunk in iter(lambda:f.read(1<<20),b''):z.update(chunk)
    return z.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--hash',action='store_true')
    args=parser.parse_args()
    sources=logged()
    plans={}
    for n in sorted(cat.ONSET):
        plans['budget '+str(n)]=cat.column_keys(n)
    for d in sorted({d for table in (cat.rows.TABLE,cat.switch_rows.TABLE) for d,start in table}):
        plans['dimension '+str(d)]=cat.row_keys(d)
    files=set(k for plan in plans.values()for k in plan)
    files.update(sources)
    records=[]
    valid=set()
    for k in sorted(files):
        p=cat.file(k)
        hits,src,ln=sources.get(k,('','',''))
        exists=p.is_file()
        if src and exists:
            status='prior PASS'
            valid.add(k)
        else:status='no PASS' if exists else 'missing'
        records.append((k,str(p.relative_to(HERE).as_posix()),status,hits,src,ln,
                        p.stat().st_size if exists else '',digest(p)if args.hash and exists else ''))
    print('Coverage index based on prior logs only. Use verify_all.py for replay.')
    for label,req in plans.items():
        miss=[k for k in req if k not in valid]
        if not miss:
            print(label,'logged',sum(sources[k][0] for k in req),'laws')
        else:print(label,'missing',', '.join(miss))
    for n in sorted(cat.ONSET):
        missing=[k for k in cat.reg_keys(n)if k not in valid]
        print('regular',n,'missing '+str(missing)if missing else 'logged')
    print('unique matched certificates',len(valid),'laws',sum(sources[k][0]for k in valid))
    if args.output:
        with args.output.open('w',encoding='utf-8',newline='')as f:
            w=csv.writer(f)
            w.writerow(('key','file','status','laws','pass_log','line','bytes','sha256'))
            w.writerows(records)


if __name__=='__main__':main()
