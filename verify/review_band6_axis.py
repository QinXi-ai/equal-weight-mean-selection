"""Apply the verified R6 profile to the residual fixed-size guard, one process per run."""
from sys import argv
from anchor_rational import F,lo as down,hi as up,sqrt
import review_band6 as water
import review_band7_geometry as geom
import review_band7_axis as axis
import review_band7_filter as filt
import review_band7_mix as mix

g=axis.g


def parameters(R,end,p,c,drop):
    assert 6<=R<end<=7 and 0<=drop<1 and p['scale']==6
    assert water.xmin<=p['x']<p['z']<=water.zmax
    g.top_total=2*end**2
    g.T,g.C,g.H=p['T']*R**2,p['C']*R**2,max(F(2),p['H']*R)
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
    g.e,g.defect=min(p['e'],F('.503')),min(p['defect'],F('.479'))/R**2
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
    assert (1-g.beta)*R*R>2 and R>=6
    assert 0<g.g and -g.g<=g.Gfloor<=g.g
    assert g.etap<g.half and g.g>=g.etap and g.Utop<=1 and 1-g.beta>2*g.g
    assert g.T*g.U>0 and g.b>0 and g.H>=2
    au=(sqrt(1+g.etaR**2/(g.U*g.stx))-1)/2
    g.e=min(g.e,up((1+au)*g.Scap/2))
    assert g.T-g.Utop*g.mass(1,g.e)>2*g.tau,(g.T,g.Utop,g.e,c,g.tau)
    assert max(F(1,10),g.tau)*(1+g.sig)<g.half
    minimum=F('.16')
    assert g.defect<=F('.479')/36 and g.f0==F('.19') and c>=minimum
    assert c**2*(1-F('.503')*drop)>=minimum**2*(1-F('.503')*g.quarter)
    assert g.stx>=g.half and g.ChiLo>0
    assert F('.18')<=g.f0<=F('.215') and g.f0+(g.quarter-g.f0)*F('.64')**2<=F('.215')
    assert 2*g.etaR<R*(1-g.beta) and g.Vmax-g.quarter+g.defect<=F('10.5')
    g.case=R
    g.capBackup=g.ChiLo,g.Gplus,g.sig,g.tup,g.Tmax,g.Scap,g.Gfloor,g.emin


def run(R,end,x,z,width,c='.185',drop='.29',depth='54',limit='6500',mode='many'):
    old=axis.water,axis.parameters,geom.branch
    try:
        axis.water,axis.parameters,geom.branch=water,parameters,water.branch
        if mode in ('probe','mean','medium','tight','shape'):
            return filt.run(R,end,x,z,width,c,drop,'poly'+mode,depth,limit)
        return mix.run(R,end,x,z,width,c,drop,depth,limit,mode)
    finally:
        axis.water,axis.parameters,geom.branch=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
