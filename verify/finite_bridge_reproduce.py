"""Package the 48-table replay, the raw index and three independent checks."""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile,ZIP_DEFLATED
import hashlib
import json
import os
import subprocess
import sys


BASE='finite_bridge_replay_bundle_2.zip'
LOG='finite_bridge_replay_result_2.log'
INDEX='finite_bridge_provenance_48.csv'
FILES=(BASE,LOG,INDEX,'remaining_v4.csv','finite_bridge_freeze.py',
       'finite_bridge_foundation_audit.py','finite_bridge_field_audit.py',
       'finite_bridge_raw_union.py')


def sha(data):return hashlib.sha256(data).hexdigest()


def pack(target):
    with ZipFile(BASE) as archive:
        assert archive.read('__main__.py')==Path('finite_bridge_freeze.py').read_bytes()
        for f,h in json.loads(archive.read('manifest.json'))['files'].items():
            assert sha(archive.read(f))==h==sha(Path(f).read_bytes())
    with ZipFile(target,'x',compression=ZIP_DEFLATED) as archive:
        archive.write(__file__,'__main__.py')
        for f in FILES:archive.write(f)
        archive.writestr('evidence.json',json.dumps({f:sha(Path(f).read_bytes()) for f in FILES}))
    print('PASS packed supplementary material',target,Path(target).stat().st_size,'bytes')


def check(package,args):
    assert args==['audit'] or (len(args)==2 and args[0]=='full' and int(args[1])>0)
    with TemporaryDirectory(prefix='fb48_',dir='.') as root:
        work=Path(root).resolve()
        with ZipFile(package) as archive:
            hashes=json.loads(archive.read('evidence.json'))
            assert set(hashes)==set(FILES)
            for name,h in hashes.items():
                data=archive.read(name)
                assert sha(data)==h
                (work/name).write_bytes(data)
        with ZipFile(work/BASE) as archive:
            for name,h in json.loads(archive.read('manifest.json'))['files'].items():
                assert Path(name).name==name and not (work/name).exists()
                raw=archive.read(name)
                assert sha(raw)==h
                (work/name).write_bytes(raw)
        env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
        def run(*cmd,stream=None):
            print('START',*cmd,flush=True)
            subprocess.run([sys.executable,'-B',*cmd],cwd=work,env=env,check=True,stdout=stream)
        run('finite_bridge_freeze.py','verify',BASE,LOG)
        if args[0]=='full':
            replay='local-replay.log'
            with (work/replay).open('xb') as f:
                run(BASE,args[1],stream=f)
            run('finite_bridge_freeze.py','verify',BASE,replay)
        run('finite_bridge_foundation_audit.py')
        run('finite_bridge_field_audit.py')
        run('finite_bridge_raw_union.py',INDEX)
    print('PASS finite bridge table 48',*args,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    if sys.argv[1]=='pack':pack(sys.argv[2])
    else:check(sys.argv[0],sys.argv[1:])
