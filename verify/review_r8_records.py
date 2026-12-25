"""Exact endpoints, volume brackets, and paired arithmetic of the R8 rectangles."""
from fractions import Fraction as F
from pathlib import Path
from review_local_mass import ceil,up
from review_r9_check import base_volume,blocks,coverage,lines,parse,signed_header
from review_r8_edges import bands,onset,plan as edges
from review_r8_mid import plan as middle
from review_r8_verified import plan as done
from review_r8_slope import REPAIRS
from review_r8_focus import plan as focus
from replay_axis import plan as upper


def old():
    return {f'u{i}':list(map(str,pars)) for i,(_,pars) in enumerate(upper())}


def plan(changes=()):
    rows={**old(),**done(),**{k:edges()[k] for k in REPAIRS}}
    assert len(set(changes))==len(changes) and set(changes)<=set(focus())
    rows.update({k:focus()[k] for k in changes})
    assert len(rows)==72 and set(rows)==set(old())|set(edges())|set(middle())
    return rows


def domains():
    return [(F(r),F(s),F(top.split()[-1])) for tag,r,s,_,_,top,_ in bands]


def area():
    rows=plan()
    regions=[tuple(map(F,v[:4])) for v in rows.values()]
    dom=domains()
    assert dom[0][0]==8 and dom[-1][1]==9 and all(a[1]==b[0] for a,b in zip(dom,dom[1:]))
    assert [top for _,_,top in dom]==list(map(F,('.789','.786','.780','.775')))
    for r,s,z in dom:
        limit=onset(r,z)
        print('PASS R8 onset',r,s,z,'upper millionths',-((-limit*10**6)//1))
    return coverage(regions,dom)


def e_range(p,x,z):
    # Work with the printed outward millionths only. The lower and upper
    # polynomial expressions bracket the unrounded settings of the guard.
    m=10**6
    U,u=F(p['U']+1,m),F(p['U'],m)
    El,Eh=F(p['etaR']-1,m),F(p['etaR'],m)
    sl,sh=F(p['S']-1,m),F(p['S'],m)
    al=ah=None
    if x:
        al=(up(1+El*El/(U*x))-1)/2
        ah=(up(1+Eh*Eh/(u*x))-1)/2
    if x<F('.5'):
        tl,th=F(p['Tup']-1,m),F(p['Tup'],m)
        L,H=El*up(tl/U),Eh*up(th/u)
        cl=max(1-th*z,min(1-F(p['T']+1,m)*x,L*L/4))
        ch=max(1-tl*z,min(1-F(p['T'],m)*x,H*H/4))
        assert 0<cl<=ch<=1
        a,b=ceil(L*up(cl)-ch),ceil(H*up(ch)-cl)
        al,ah=(min(al,a),min(ah,b)) if x else (a,b)
    assert 0<al<=ah
    lo=min(F('.91'),ceil((1+al)*sl/2))
    hi=min(F('.91'),ceil((1+ah)*sh/2))
    assert 0<lo<=hi
    return lo,hi


def check_block(key,pars,block,limit=None):
    R,S,x,z,w,c,f=map(F,pars)
    assert (c,f)==(F('.185'),F('.29')) or (key in focus() and pars==focus()[key])
    assert c>=F('.15') and 0<=f<1
    assert c*c*(1-f*F('.91'))>=F('.15')**2*(1-F('.91')/4)
    low=x<F('.5')
    if limit is None:limit=45000 if key in REPAIRS else 15000
    p,record,v,vol=parse(block,[*pars,str(limit)],'wide' if low else 'axis')
    assert p['scale']==8*10**6 and p['defect']==680000 and p['e']==910000
    assert p['tau']<=265000 and p['H']>=290000 and p['T']>=430000 and p['U']>=430000
    assert p['etaR']<=1900000 and p['kap']>=580000 and p['b']>=797000
    assert p['C']>=170000 and p['Gmin']>=0 and p['floorG']>=-p['g']
    assert 0<p['tcap']<333333
    if not x:assert p['floorG']>=0
    a,b=base_volume(p,R,z)
    lo,hi=e_range(p,x,z)
    assert a*lo<=vol<=b*hi,(key,a*lo,vol,b*hi)
    return record,v


def original(files):
    parts=[]
    for i,key in enumerate('abcd'):
        name='axis8_'+key+'1.log'
        second=f'shm_high1_{27+i}_replay_axis.log'
        files.update((name,second))
        a,b=lines(name),lines(second)
        assert b[0]=='exact engine fractions' and a[1:]==b[2:]
        if not i:ref=signed_header(b)
        assert signed_header(['',*a])==signed_header(b)==ref
        assert len(a)==5+20*sum(k==key for k,_ in upper())
        parts.extend(blocks(b))
    assert len(parts)==11
    joint=[]
    for name in ('axis8_afraction1.log','axis8_bcdfraction1.log'):
        files.add(name)
        raw=lines(name)
        assert raw[0]=='exact engine fractions' and signed_header(raw)==ref
        joint.extend(blocks(raw))
    assert joint==parts
    return dict(zip(old(),parts,strict=True)),ref


def basic(key,pars,files,ref,fresh=True):
    tag='mid' if key in middle() else 'edges'
    src=f'shm_r8_mid_{key}.log' if tag=='mid' else f'shm_r8_edges_default_{key}.log'
    files.add(src)
    raw=lines(src)
    r,s,x,z=map(F,pars[:4])
    v=(1/r-1/s)*(z-x)
    assert raw[0]==f'R8 {tag} mpq jobs {[key]}' and signed_header(raw)==ref
    assert len(raw)==27 and raw[-1]==f'PASS R8 {tag} {[key]} area {v}'
    if fresh:
        src=f'shm_r8_verified_fraction_{key}.log'
        files.add(src)
        other=lines(src)
        assert other[0]==f'R8 verified Fraction jobs {[key]}' and signed_header(other)==ref
        assert other[6:-1]==raw[6:-1] and other[-1]==f'PASS R8 verified {[key]} area {v}'
    return raw[6:-1]


def exact(key,pars,files,ref,engine):
    assert engine in ('default','fraction')
    route='tprofile' if pars==focus().get(key) else 'exact'
    name=f'shm_r8_{route}_{engine}_{key}.log'
    files.add(name)
    raw=lines(name)
    r,s,x,z=map(F,pars[:4])
    v=(1/r-1/s)*(z-x)
    kind='mpq' if engine=='default' else 'Fraction'
    assert raw[0]==f'R8 slope {kind} jobs {[key]}' and signed_header(raw)==ref
    if route=='tprofile':
        msg=raw.pop()
        assert msg.startswith(f'PASS R8 t-profile {[key]} ')
        leaves,rescued,failed=map(int,msg.split()[-3:])
        assert leaves>=2*rescued>0 and failed>=0
        if engine=='fraction':assert msg==lines(f'shm_r8_tprofile_default_{key}.log')[-1]
        assert raw.pop()==f'PASS R8 focus {[key]}'
    assert raw[-4:]==[f'PASS R8 slope {[key]} area {v}',f'PASS R8 direct {kind} {[key]}',
                      f'PASS R8 signed {[key]}',f'PASS R8 exact {[key]}']
    chunks=[s for s in raw[6:-4] if not s.startswith('progress ')]
    assert len(chunks)==20
    count=int(chunks[3].split()[5])
    notices=[int(s.split()[1]) for s in raw if s.startswith('progress ')]
    assert notices==list(range(10000,count+1,10000))
    return chunks


def totals(info):
    return [sum(row) for row in list(zip(*info))[:4]]+[max(row[-1] for row in info)]


def audit(fresh=True,subset=None,changes=()):
    files=set()
    data,ref=original(files)
    records=[]
    regions=[]
    volume=F(0)
    rows=plan(changes)
    if subset is not None:
        assert set(subset)<=set(rows) and len(subset)==len(set(subset))
        rows={k:rows[k] for k in subset}
    for key,pars in rows.items():
        if key in data:block=data[key]
        elif key in done():block=basic(key,pars,files,ref,fresh)
        else:
            block=exact(key,pars,files,ref,'default')
            if fresh:assert block==exact(key,pars,files,ref,'fraction')
        record,v=check_block(key,pars,block)
        records.append(record)
        regions.append(tuple(map(F,pars[:4])))
        volume+=v
        data[key]=block
        print('PASS R8',key,'region',*regions[-1],'water and residual',*record)
    if subset is None:assert area()==coverage(regions,domains())==volume==F(78238297,7211880000)
    stats=totals(records)
    print('PASS R8','paired' if fresh else 'primary',len(rows),'rectangles',
          20*len(rows),'stable lines','area',volume,'totals',stats)
    return files,rows,data,stats


if __name__=='__main__':
    from sys import argv
    from os import chdir
    if not __debug__:raise RuntimeError('Run without -O')
    chdir(Path(__file__).resolve().parent)
    assert argv[1] in ('paired','primary','area')
    if argv[1]=='area':print('PASS R8 planned area',area())
    else:audit(argv[1]=='paired',argv[2:] or None,tuple(focus()))
