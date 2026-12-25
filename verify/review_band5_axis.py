"""R5 axis entry. Uses the R5 small-variance proof and the raw adjacent branch derivative."""
from sys import argv
from anchor_rational import F,lo,hi,sqrt
import review_band5 as water
import review_band6_axis as runner
import review_band6_edge as edge
import review_band7_geometry as geom

g=runner.g


def parameters(R,end,p,c,drop):
    fixed=hasattr(g,'fixed_profile')
    if fixed:
        assert (R,end,p['x'],p['z'])==g.fixed_profile.args and p['scale']==g.fixed_profile.band
        assert ((4<=R<end<=5 and F('.78')<=p['x']<p['z']<=F('.94')) or
                (5<=R<end<=6 and F('.787')<=p['x']<p['z']<=F('.856')))
        assert g.fixed_profile.small_ok
    else:
        assert 5<=R<end<=6 and p['scale']==5
        assert water.xmin<=p['x']<p['z']<=water.zmax
    assert 0<=drop<1
    g.top_total=2*end**2
    g.T,g.C,g.H=p['T']*R**2,p['C']*R**2,max(F(1) if fixed else F('1.38810'),p['H']*R)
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
    g.e,g.defect=min(p['e'],F('.625')),min(p['defect'],F('.566098'))/R**2
    if fixed:g.e,g.defect=p['e'],p['defect']/R**2
    g.g=max(g.etap,-g.Gfloor)
    g.pi=min(p['pair'],g.beta+g.g*g.g)
    g.cut,g.fall=c,drop
    g.ell=p['ell']
    g.Utop=g.down_top=1-p['eta']
    g.Gplus,g.Gmin=p['G'],p['Gmin']
    g.J0=lo((1-(p['z']/(2*R**2*g.b-p['z']))**2)/4)
    assert 0<g.Scap<=1 and 0<g.ChiHi<=1 and 0<g.emin and 0<g.etap
    assert 0<=g.Gmin<=g.g and g.J0>0
    g.rat0=(3-2*g.ell)/(1+2*g.ell)
    g.Vmax=hi((F(3,2)-g.ell)**2/((1+2*g.ell)*g.J0))
    assert g.Vmax<g.T*g.b and 0<g.ell<g.half and 1-g.beta>F(4,R**2)
    assert (1-g.beta)*R*R>2
    assert 0<g.g and -g.g<=g.Gfloor<=g.g
    assert g.etap<g.half and g.g>=g.etap and g.Utop<=1 and 1-g.beta>2*g.g
    assert g.T*g.U>0 and g.b>0 and g.H>1
    au=(sqrt(1+g.etaR**2/(g.U*g.stx))-1)/2
    g.e=min(g.e,hi((1+au)*g.Scap/2))
    if fixed:
        assert g.e<=F('.625') and 2*g.tau<1
        assert g.defect>0 and g.defect<F(1,4)
    else:assert max(g.T-g.Utop*g.mass(1,g.e),F('1.6900'))>2*g.tau
    assert max(F(1,10),g.tau)*(1+g.sig)<g.half
    minimum=F('.16')
    if not fixed:assert g.defect<=F('.566098')/25
    assert g.f0==F('.18') and c>=minimum
    assert c**2*(1-F('.625')*drop)>=minimum**2*(1-F('.625')*g.quarter)
    assert c*(1-F('.625')*drop)>=minimum*(1-F('.625')*g.quarter)
    assert g.stx>=g.half and g.ChiLo>0
    assert g.f0+(g.quarter-g.f0)*g.small_limit**2<=F('.208')
    assert 2*g.etaR<R*(1-g.beta) and g.Vmax-g.quarter+g.defect<=F('10.5')
    # The low-pair sign is already checked on every profile leaf. The
    # stronger endpoint-product test for a particular rotation is local
    # to latent.direct and the fallback in latentscore.
    g.case=R
    g.capBackup=g.ChiLo,g.Gplus,g.sig,g.tup,g.Tmax,g.Scap,g.Gfloor,g.emin
    print('sector constants',{'e':hi(g.e),'defect':hi(g.defect),'Tmin':lo(g.T),
          'T0 crude':lo(g.T-g.Utop*g.mass(1,g.e)),'f0':g.f0,'limit':g.small_limit},flush=True)


def sector(R,end,x,z,width,c='.185',drop='.29',depth='54',limit='6500',mode='mean'):
    axis=runner.axis
    old=axis.water,axis.parameters,geom.branch,geom.zmax,g.f0
    assert not hasattr(g,'small_limit')
    try:
        axis.water,axis.parameters=water,parameters
        # A slope of the adjacent branch is only used with that very branch.
        geom.branch,geom.zmax=water.raw_branch,water.zmax
        g.f0,g.small_limit=F('.18'),F('.63')
        if hasattr(g,'fixed_profile'):
            axis.water=g.fixed_profile
            assert mode=='mean'
            return runner.filt.run(R,end,x,z,width,c,drop,mode,depth,limit)
        return runner.filt.run(R,end,x,z,width,c,drop,'poly'+mode,depth,limit)
    finally:
        axis.water,axis.parameters,geom.branch,geom.zmax,g.f0=old
        del g.small_limit


def run(*args,maxsplit=4,diagnostic=False):
    old=runner.run
    try:
        runner.run=sector
        return edge.run(*args,maxsplit=maxsplit,diagnostic=diagnostic)
    finally:
        runner.run=old


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diagnostic=True)
    elif not run(*argv[2:],maxsplit=int(argv[1])):raise SystemExit(1)
