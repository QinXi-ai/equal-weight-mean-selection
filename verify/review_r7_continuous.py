"""Continuous R7 profile with rational subdivision in the physical t interval.
Run one sector per process.  Usage: mode key R S x z width cut rate.
"""
from collections import Counter
from fractions import Fraction
from json import dump
from pathlib import Path
from types import FunctionType
import os
from sys import argv
from time import monotonic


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
    L=g.etaR*sqrt(p['Tup']/g.U)
    chi=max(g.ChiLo,min(g.ChiHi,L*L/4))
    au=up(L*sqrt(chi)-chi)
    if g.stx:au=min(au,(sqrt(1+g.etaR**2/(g.U*g.stx))-1)/2)
    g.e=min(g.e,up((1+au)*g.Scap/2))
    assert g.T-g.Utop*g.mass(1,g.e)>2*g.tau,(g.T,g.Utop,g.e,c,g.tau)
    assert max(F(1,10),g.tau)*(1+g.sig)<g.half
    minimum=F('.17')
    assert g.defect<=F('.76')/49 and g.f0==F('.19') and c>=minimum
    assert c**2*(1-F('.91')*drop)>=minimum**2*(1-F('.91')*g.quarter)
    assert 0<=g.stx<g.stz<=F('.823') and 0<g.ChiLo<=g.ChiHi and g.e>0
    assert F('.18')<=g.f0<=F('.215') and g.f0+(g.quarter-g.f0)*F('.64')**2<=F('.215')
    assert 2*g.etaR<R*(1-g.beta) and g.Vmax-g.quarter+g.defect<=F('10.5')
    g.case=R
    g.capBackup=g.ChiLo,g.Gplus,g.sig,g.tup,g.Tmax,g.Scap,g.Gfloor,g.emin


def run(engine,key,*spec):
    assert engine in ('default','1','2','3','4','6','8') and len(spec)==7
    if engine!='default':os.environ['COLT_FRACTION']='1'
    global F,g,sqrt,up,down
    from anchor_rational import F,sqrt,hi as up,lo as down
    import guard_axis_shift as g
    import review_band7 as water
    import review_axis_latent as law
    import review_band6_slope as slope
    import review_band6_edge as edge
    import review_r8_signed as signed
    import review_r8_zero as zero
    import review_r8_tprofile as profile
    import review_r8_parallel as parallel
    import review_r8_exact as exact
    assert g is law.g is slope.g is edge.g is zero.g
    assert (engine!='default')==(F is Fraction)
    R,S,x,z,width,cut,rate=map(F,spec)
    print('BEGIN R7 continuous',key,F.__name__,R,S,x,z,width,cut,rate,flush=True)
    start=monotonic()
    water.preliminary()
    g.table()
    p=water.verify(R,S,x,z,width)
    assert p
    parameters(R,S,p,cut,rate)
    print('BEGIN axis',key,'precheck seconds',round(monotonic()-start,3),flush=True)
    old=g.scores,g.box,g.geometry_slices
    quick=tuple(map(F,('.3','.35','.4','.45','.5','.55','.6','.65','.75','1')))
    def scores(*args):
        fresh=law.direct(*args,tilts=quick)
        if fresh and fresh[4]<=F('.23'):return fresh
        fallback=old[0](*args)
        if not fallback or fallback[0]>1:return fresh or fallback
        if fresh and fresh[-1]<=fallback[-1]:return fresh
        return fallback
    assert not hasattr(g,'slope_moments') and not hasattr(g,'edge_ratio')
    stats=Counter()
    try:
        if not x:g.geometry_slices=zero.geometry_slices
        g.slope_moments=slope.moments
        g.edge_ratio=edge.ratio
        inner=FunctionType(slope.box.__code__,vars(g),slope.box.__name__,slope.box.__defaults__)
        g.box=profile.coupled(g,inner,stats)
        with signed.install():
            g.scores=scores
            if engine=='default':
                verify=FunctionType(exact.verify.__code__,vars(g),exact.verify.__name__,exact.verify.__defaults__)
                result=verify(limit=45000)
            else:
                result=parallel.breadth(g,int(engine))
    finally:
        g.scores,g.box,g.geometry_slices=old
        del g.slope_moments,g.edge_ratio
        print('t splits',key,stats['leaf'],stats['rescued'],stats['failed'],flush=True)
    assert result and 0<=result[1]<result[0]<=45000 and 0<result[2]['ratio']<=1
    print('PASS R7 continuous',key,F.__name__,R,S,x,z,width,cut,rate,'area',(1/R-1/S)*(z-x),
          'seconds',round(monotonic()-start,3),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    run(*argv[1:])

