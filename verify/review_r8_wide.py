"""Retain the R8 axis estimates for boxes below z=.50, including z=0.

The z=0 boundary is an outer limit for finite budgets. No division by
the lower endpoint is used there. The optional geometry pruning in
guard_axis_shift is then omitted and its unchanged input bounds returned.
"""
from sys import argv
import guard_axis_shift as g
from anchor_rational import F,lo,hi,sqrt


def parameters(R,end,p,c,drop):
    assert 8<=R<end<=9 and p['scale']==8 and 0<=drop<1
    assert 0<=p['x']<p['z']<=F('.50')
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
    g.b,g.U,g.kap,g.e,g.defect=p['b'],p['U'],p['kap'],p['e'],p['defect']/R**2
    g.g=max(g.etap,-g.Gfloor)
    g.pi=min(p['pair'],g.beta+g.g*g.g)
    g.cut,g.fall=c,drop
    g.ell=p['ell']
    g.Utop=g.down_top=1-p['eta']
    g.Gplus,g.Gmin=p['G'],p['Gmin']
    g.J0=lo((1-(p['z']/(2*R**2*g.b-p['z']))**2)/4)
    assert 0<g.Scap<=1 and 0<g.ChiLo<=g.ChiHi<=1 and 0<g.emin and 0<g.etap
    assert 0<=g.Gmin<=g.g and g.J0>0
    g.rat0=(3-2*g.ell)/(1+2*g.ell)
    g.Vmax=hi((F(3,2)-g.ell)**2/((1+2*g.ell)*g.J0))
    assert g.Vmax<g.T*g.b and 0<g.ell<g.half and 1-g.beta>F(4,R**2)
    assert (1-g.beta)*R*R>2 and R>=8
    assert g.g>0 and -g.g<=g.Gfloor<=g.g
    assert g.etap<g.half and g.g>=g.etap and g.Utop<=1 and 1-g.beta>2*g.g
    assert g.T*g.U>0 and g.b>0
    # a = E0 sqrt(t chi/U)-chi. The maximum of L sqrt(chi)-chi
    # over a closed chi interval occurs at the clipped vertex L**2/4.
    L=g.etaR*sqrt(p['Tup']/g.U)
    chi=max(g.ChiLo,min(g.ChiHi,L*L/4))
    au=hi(L*sqrt(chi)-chi)
    if g.stx:au=min(au,(sqrt(1+g.etaR**2/(g.U*g.stx))-1)/2)
    g.e=min(g.e,hi((1+au)*g.Scap/2))
    assert 0<g.e<=F('.91') and g.T-g.Utop*g.mass(1,g.e)>2*g.tau
    assert max(F(1,10),g.tau)*(1+g.sig)<g.half
    minimum=F('.15')
    assert g.defect<=F('.68')/64 and g.f0==F('.19') and c>=minimum
    assert c**2*(1-F('.91')*drop)>=minimum**2*(1-F('.91')*g.quarter)
    assert F('.18')<=g.f0<=F('.215') and g.f0+(g.quarter-g.f0)*F('.64')**2<=F('.215')
    assert 2*g.etaR<R*(1-g.beta) and g.Vmax-g.quarter+g.defect<=F('10.5')
    g.case=R
    g.capBackup=g.ChiLo,g.Gplus,g.sig,g.tup,g.Tmax,g.Scap,g.Gfloor,g.emin


def no_pruning(B0,B1,y0):
    assert g.stx==0
    R,S=g.chiN
    # Feed back only bounds already known at entry.
    g.feed=[(g.tmin*S,g.tup/S**2,g.C/S**2,g.tup/R**2,g.ChiLo,g.ChiHi,g.U,g.Utop,
             g.H,g.Gmin,g.Gplus,g.sig,g.quarter-g.defect,g.emin)]
    return lambda a,r,rmin,need:a


def sector(R,end,left,right,width,cut='.185',rate='.29',limit='10000'):
    R,end,left,right,width,cut,rate=map(F,(R,end,left,right,width,cut,rate))
    print('BEGIN wide',R,end,left,right,width,cut,rate,limit,flush=True)
    p=g.water.verify(R,end,left,right,width,True,scale=8)
    parameters(R,end,p,cut,rate)
    old=g.geometry_slices
    try:
        if not left:g.geometry_slices=no_pruning
        data=g.verify(limit=int(limit))
    finally:
        g.geometry_slices=old
    assert data is not False
    print('PASS wide',R,end,left,right,width,cut,rate,*data[:2],flush=True)
    return data


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    g.table()
    sector(*argv[1:])
