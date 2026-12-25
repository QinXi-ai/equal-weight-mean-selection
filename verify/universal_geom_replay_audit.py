"""Compare a completed replay to its exact CSV inputs and prior tree logs.

This checks consistency of records. It does not run the mathematical proofs.
"""
from ast import literal_eval
from csv import reader
from hashlib import sha256
from pathlib import Path
import sys


INITIAL={'cells1':258,'cells2':145,'center_cells1':91,'frontier1':555,
         'minimum1':1115,'four1':34,'four2':14,'four3':15}
INITIAL.update({'rotate'+str(index):count for index,count in (
    (1,1),(2,4),(3,2),(4,3),(5,2),(6,5),(7,1),(8,1),(9,1),
    (10,1),(11,2),(12,1),(15,3),(17,1),(18,1),(19,1),(22,1))})
SNAPSHOTS=(INITIAL,{**INITIAL,'rotate24':1},{**INITIAL,'rotate23':1,'rotate24':1})


def audit(path):
    manifests={}
    verified={}
    trees={}
    parameters={}
    lines=Path(path).read_text(encoding='utf-8-sig').splitlines()
    for line in lines:
        if line.startswith('parameters '):
            tag=line.split()[1]
            assert tag not in parameters
            parameters[tag]=line
        if line.startswith('manifest '):
            _,filename,rows,digest=line.split()
            file=Path(filename)
            assert file.parent==Path('.') and file.name.startswith('universal_geom_')
            assert file.suffix=='.csv' and sha256(file.read_bytes()).hexdigest()==digest
            name=file.stem[len('universal_geom_'):]
            assert name not in manifests
            manifests[name]=(file,int(rows))
        if line.startswith('verified '):
            _,name,count=line.split()
            assert name not in verified
            verified[name]=int(count)
        if line.startswith('tree '):
            _,name,d,n,h,method,depth=line.split('{')[0].split()
            key=name,int(d),int(n)
            assert key not in trees
            trees[key]=(int(h),method,int(depth),literal_eval(line[line.index('{'):]))
    assert verified=={name:count for name,(_,count) in manifests.items()}
    keys=set()
    expected=set()
    regular=0
    for name,(file,count) in manifests.items():
        with file.open(encoding='ascii') as stream:
            data=list(reader(stream))[1:]
        assert count==len(data)>0
        for row in data:
            d,n,h=map(int,row[:3])
            assert (d,n) not in keys
            keys.add((d,n))
            regular+=int(h==0)
            if name.startswith(('four','rotate')):
                key=name,d,n
                method,depth=('four',22) if name.startswith('four') else (row[3],int(row[4]))
                assert trees[key][:3]==(h,method,depth)
                expected.add(key)
        if not name.startswith(('four','rotate')):continue
        old=set()
        for line in file.with_suffix('.log').read_text(encoding='utf-8-sig').splitlines():
            if not line.startswith('cell '):continue
            _,d,n,h,*other=line.split('{')[0].split()
            key=name,int(d),int(n)
            assert key not in old
            old.add(key)
            if other:assert (other[0],int(other[1]))==trees[key][1:3]
            assert trees[key][0]==int(h)
            assert literal_eval(line[line.index('{'):])==trees[key][-1],key
        assert old=={key for key in expected if key[0]==name}
    assert set(trees)==expected
    if any(row[1]=='extended' for row in trees.values()):
        assert set(parameters)=={'D','E'}
        prior=Path('universal_geom_pair3.log').read_text(encoding='utf-8-sig').splitlines()
        for tag in parameters:
            i=next(i for i,l in enumerate(prior) if l.startswith('parameters '+tag+' '))
            assert parameters[tag]==prior[i]+' '+prior[i+1]+' matrices 9 directions 27'
    assert len(manifests)>0
    summary=lines[-1]
    assert summary.startswith(('PASS all registered tables files ','PASS subset files '))
    if summary.startswith('PASS all registered tables files '):
        assert verified in SNAPSHOTS,('unexpected ledger snapshot',verified)
    else:
        assert all(SNAPSHOTS[-1].get(name)==count for name,count in verified.items())
    for token,count in [('files',len(manifests)),('distinct cells',len(keys)),
                        ('regular',regular),('adjacent',len(keys)-regular),
                        ('dimensions',len({d for d,n in keys}))]:
        assert f' {token} {count} ' in summary
    actual=literal_eval(summary[summary.index('{'):summary.rindex('}')+1])
    total=[t[-1] for t in trees.values()]
    if total:
        assert actual=={'nodes':sum(t['nodes'] for t in total),
                        'maxdepth':max(t['depth'] for t in total),
                        'refine':sum(t.get('refine',0) for t in total)}
    print('PASS',path,'input digests',len(manifests),'distinct cells',len(keys),
          'additional parameter certificates',len(parameters),
          'identical prior trees',len(trees),'tree counts',actual)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    for src in sys.argv[1:] or ['universal_geom_replay1.log']:audit(src)
