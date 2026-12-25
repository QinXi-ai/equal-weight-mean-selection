"""Isolated use of the existing affine box checker with the band-7 profile.

Run in a separate process. No old program or certificate is edited.
"""
from sys import argv
from time import monotonic
from collections import Counter
from anchor_rational import F,lo as down,hi as up,sqrt
import guard_axis_shift as g
import review_band7 as water
from review_axis_latent import direct,shapes
from review_band7_geometry import Tail


def parameters(R,end,p,c,drop):
    assert 7<=R<end<=8 and 0<=drop<1 and p['scale']==7
    g.top_total=2*end**2
    g.T,g.C,g.H=p['T']*R**2,p['C']*R**2,p['H']*R
    g.Scap,g.Gfloor,g.Tmax=p['S'],p['floorG'],p['tcap']
    g.etaR=p['etaR']
    g.tup=p['Tup']*end**2
    g.ChiLo=max(0,1-p['Tup']*p['z'])
    g.stx,g.stz=p['x'],p['z']
    g.truT=p['T']
    g.chiN=R,end
    g.ubT,g.ubU,g.ubH,g.ubC,g.ubG,g.ubChi=g.T,p['U'],g.H,g.C,p['Gmin'],1-p['T']*g.stx
    g.ChiHi=1-p['T']*p['x']
    g.emin=p['kap']*p['H']*p['T']/((1-p['eta'])*(1-2*p['T']/end))
    g.etap=1-p['b']
    g.tmin=p['T']/end
    g.beta,g.tau,g.sig=p['beta'],p['tau'],p['sig']
    g.b,g.U,g.kap=p['b'],p['U'],p['kap']
    g.e,g.defect=min(p['e'],F('.91')),min(p['defect'],F('.76'))/R**2
    g.g=max(g.etap,-g.Gfloor)
    g.pi=min(p['pair'],g.beta+g.g*g.g)
    g.cut,g.fall=c,drop
    g.ell=p['ell']
    g.Utop=g.down_top=1-p['eta']
    g.Gplus,g.Gmin=p['G'],p['Gmin']
    g.J0=down((1-(p['z']/(2*R**2*g.b-p['z']))**2)/4)
    assert 0<g.Scap<=1 and 0<g.ChiHi<=1 and 0<g.emin and 0<g.etap
    assert 0<=g.Gmin<=g.g and g.J0>0
    g.rat0=(3-2*g.ell)/(1+2*g.ell)
    g.Vmax=up((F(3,2)-g.ell)**2/((1+2*g.ell)*g.J0))
    assert g.Vmax<g.T*g.b and 0<g.ell<g.half and 1-g.beta>F(4,R**2)
    assert (1-g.beta)*R*R>2 and R>=7
    assert 0<g.g and -g.g<=g.Gfloor<=g.g
    assert g.etap<g.half and g.g>=g.etap and g.Utop<=1 and 1-g.beta>2*g.g
    assert g.T*g.U>0 and g.b>0 and g.H>2
    q=g.etaR**2/(g.U*g.stx)
    au=(sqrt(1+q)-1)/2
    g.e=min(g.e,up((1+au)*g.Scap/2))
    assert g.T-g.Utop*g.mass(1,g.e)>2*g.tau,(g.T,g.Utop,g.e,c,g.tau)
    assert max(F(1,10),g.tau)*(1+g.sig)<g.half
    minimum=F('.17')
    assert g.defect<=F('.76')/49 and g.f0==F('.19') and c>=minimum
    assert c**2*(1-F('.91')*drop)>=minimum**2*(1-F('.91')*g.quarter)
    assert g.stx>=g.half and g.ChiLo>0
    assert F('.18')<=g.f0<=F('.215') and g.f0+(g.quarter-g.f0)*F('.64')**2<=F('.215')
    assert 2*g.etaR<R*(1-g.beta) and g.Vmax-g.quarter+g.defect<=F('10.5')
    g.case=R
    g.capBackup=g.ChiLo,g.Gplus,g.sig,g.tup,g.Tmax,g.Scap,g.Gfloor,g.emin


def scores(*args):
    new=direct(*args,tilts=tuple(map(F,('1','.7','.5','.4','.3','.25'))))
    if new:return new
    return g.latentscore(*args)


def mean_cap(B1,y0,m0):
    """Outward cap on the exceptional group's mean of g_i with masses t_i."""
    if m0<=0:return g.etap
    au=(sqrt(1+g.etaR**2/(g.U*g.stx))-1)/2
    K=(1+au)*g.Scap
    Hup=sqrt(min(g.tup*g.ChiHi,g.chiN[1]**2/(4*g.stx))*g.Utop)
    lo=g.newG+B1/(2*g.T*g.H)
    hi=g.etap
    if hi<=lo:return hi
    for _ in range(12):
        x=(lo+hi)/2
        w=min(Hup*(g.etap-x)/g.U,au-g.H*(x-g.newG)/g.Utop)
        c=m0*(g.H*(x-(g.newG+B1/(2*g.T*g.H))))**2
        if w<=0 or 2*c>B1*w or c*(K-w)>B1*max(0,K/2-y0)*w:
            hi=x
        else:
            lo=x
    return hi


def with_cap(mode,initial):
    data=[]
    def cost(B0,B1,y0,y1,m0,m1,P):
        data[:]=[B1,y0,m0]
        return initial(B0,B1,y0,y1,m0,m1,P)
    def evaluate(*args):
        cap=mean_cap(*data)
        if mode=='mean':
            row=direct(*args,mean_cap=cap)
        elif mode=='tight':
            row=shapes(*args,n=6,mean_cap=cap)
        else:
            tilts=tuple(map(F,('1','.75','.6','.5','.45','.4','.35','.3')))
            row=shapes(*args,n=3,mean_cap=cap,tilts=tilts)
        return row or g.latentscore(*args)
    return cost,evaluate


def verify(depth,limit):
    maximum=g.Vmax-g.quarter+g.defect
    todo=[((F(0),maximum,F(0),g.e,F(0),F(1)),0)]
    volume=F(0)
    maxima={}
    issues=Counter()
    count=skip=deep=0
    while todo:
        b,d=todo.pop()
        l,h,a,c,x,y=b
        reply=g.box(*b)
        if isinstance(reply,dict):
            volume+=(h-l)*(c-a)*(y-x)
            count+=1
            skip+=int(not reply)
            deep=max(deep,d)
            for k,v in reply.items():
                assert hasattr(v,'numerator') and hasattr(v,'denominator')
                maxima[k]=max(maxima.get(k,F(0)),up(v))
            if count%500==0:print('progress',count,skip,deep,issues,flush=True)
            continue
        issues[reply]+=1
        if d>=depth or count>=limit:
            vals=g.box(*b,debug=True)
            if isinstance(vals,dict):vals={k:round(float(v),6) for k,v in vals.items()}
            print('FAIL axis',reply,tuple(round(float(v),7) for v in b),
                  d,count,issues,vals,flush=True)
            return False
        size=((h-l)/(h+F('.1')),3*(c-a),y-x)
        j=2*max(range(3),key=size.__getitem__)
        mid=(b[j]+b[j+1])/2
        for vals in [(b[j],mid),(mid,b[j+1])]:
            todo.append((b[:j]+vals+b[j+2:],d+1))
    assert volume==maximum*g.e and type(volume) is F
    assert all(type(v) is F for v in maxima.values())
    assert maxima.get('ratio',F(0))<=1
    print('PASS axis verification','leaves',count,'excluded',skip,'depth',deep,'volume',volume)
    print('outward millionths',{k:int(-((-v*10**6)//1)) for k,v in maxima.items()},flush=True)
    return count,skip,maxima


def sector(R,end,left,right,width,cut,rate='.29',mode='probe',depth='40',limit='20000'):
    start=monotonic()
    R,end,left,right,width,cut,rate=map(F,(R,end,left,right,width,cut,rate))
    how=mode.removeprefix('poly')
    assert how in ('probe','fast','direct','shape','mean','tight','medium')
    water.preliminary()
    p=water.verify(R,end,left,right,width)
    assert p is not None
    if not p:
        print('PASS no remaining profiles')
        return True
    parameters(R,end,p,cut,rate)
    print('BEGIN axis',R,end,left,right,width,cut,rate,mode,'precheck seconds',
          round(monotonic()-start,2),flush=True)
    old,initial,geometry=g.scores,g.bound_cost,g.geometry_slices
    try:
        if how!=mode:
            tail=Tail(R,end,left,right,p['beta'],p['T'],p['Tup'])
            g.geometry_slices=tail.adjusted(g,geometry)
            print('profile extents',{str(x):tuple(round(float(w),6) for w in tail.extent(x) or ())
                                     for x in map(F,('.25','.5','.75','1','1.25'))},flush=True)
        if how in ('mean','tight','medium'):
            g.bound_cost,g.scores=with_cap(how,initial)
        else:
            g.scores={'probe':direct,'fast':scores,'direct':direct,'shape':shapes}[how]
        if how=='probe':
            for point in [('1.24155','.291694','.933597'),('1.12','.28','.8'),
                          ('1.5','.25','.84'),('1.45','.24','.70'),
                          ('1.3','.27','.90'),('1.28','.21','.93')]:
                values=[v for x in point for v in (F(x),F(x)+F('.00001'))]
                row=g.box(*values,debug=True)
                print('probe',point,row if isinstance(row,str) else {
                      k:round(float(v),6) for k,v in row.items()},flush=True)
            return True
        ans=verify(int(depth),int(limit))
        print('END axis',R,end,left,right,width,cut,rate,mode,'passed',bool(ans),
              'seconds',round(monotonic()-start,2),flush=True)
        return ans
    finally:
        g.scores,g.bound_cost,g.geometry_slices=old,initial,geometry


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if len(argv)<7:raise SystemExit('R end left right width cut [rate] [mode] [depth] [limit]')
    if not sector(*argv[1:]):raise SystemExit(1)
