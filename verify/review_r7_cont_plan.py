"""R7 experimental rectangles and standalone job manifests."""
from fractions import Fraction as F
from json import dump
from pathlib import Path
from sys import argv
from review_r8_slope import imports
from review_onset_square import square


bands=('a 7 7.125 .820','b 7.125 7.375 .816','c 7.375 7.625 .807','d 7.625 8 .800')


def trial():
    rows={}
    for item in bands:
        tag,r,s,top=item.split()
        assert min(square(F(r),F(top)))>0
        rows[tag+'0']=[r,s,'0','.06','.012','.175','.10']
        rows[tag+'1']=[r,s,'.38','.46','.014','.175','.10']
        rows[tag+'2']=[r,s,'.68','.74','.010','.185','.29']
        start={'a':'.810','b':'.806','c':'.797','d':'.790'}[tag]
        rows[tag+'3']=[r,s,start,top,'.006','.185','.29']
    return rows


def recipe(prefix,rows,modes=('default',),parallel=32,testing=True,script='review_r7_continuous.py'):
    assert prefix.startswith('shm_r7_')
    files=imports(script)
    assert not any(f.endswith('.csv') for f in files)
    jobs=[[f'{prefix}_{mode}_{key}.log',[script,mode,key,*spec]]
          for mode in modes for key,spec in rows.items()]
    assert not any(Path(name).exists() for name,cmd in jobs)
    obj=dict(files=files,jobs=jobs,parallel=min(parallel,len(jobs)))
    if testing:obj['allow_rejection']=True
    with open(prefix+'.json','x',encoding='utf-8',newline='\n') as dst:
        dump(obj,dst,indent=1)
        dst.write('\n')
    print(prefix,len(files),len(jobs),obj['parallel'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    recipe('shm_r7_cont1',trial())
