"""Rational R9 sectors below the previous lower end z=.67.

For 0<=z<=.5 we use the same profile and joint guard, with no call to
the optional four-corner test on boxes touching z=0. Every original
parameter check is kept except the former restriction to z >= .5.
"""
import sys
import guard_joint_shift as g
from anchor_rational import F,lo,hi


def parameters(R,end,p,c,drop):
    assert 9<=R<end<=10 and p['scale']==9 and 0<=drop<1
    assert 0<=p['x']<p['z']<=F('.67')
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
    g.g,g.pi,g.beta,g.tau,g.sig=p['g'],p['pair'],p['beta'],p['tau'],p['sig']
    g.b,g.U,g.kap,g.e,g.defect=p['b'],p['U'],p['kap'],p['e'],p['defect']/R**2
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
    assert g.T-g.Utop*g.mass(1,g.e)>2*g.tau,(g.T,g.Utop,g.e,g.cut,g.tau)
    assert max(F(1,10),g.tau)*(1+g.sig)<g.half
    minimum=F('.13')
    assert g.defect<=F('.60')/81 and g.f0==F('.21') and c>=minimum
    assert c**2*(1-g.e*drop)>=minimum**2*(1-g.e*g.quarter)
    assert g.e==F('.87') and g.etaR<=F('1.90') and g.etaR<2*(1-g.beta)
    g.case=R


def sector(R,end,left,right,width,cut,rate='.29',limit='9000'):
    R,end,left,right,width,cut,rate=map(F,(R,end,left,right,width,cut,rate))
    print('BEGIN lower',R,end,left,right,width,cut,rate,limit,flush=True)
    p=g.water.verify(R,end,left,right,width,True,scale=9)
    parameters(R,end,p,cut,rate)
    old=g.geometry_slices
    try:
        if not left:
            g.geometry_slices=lambda *args:lambda *args:True
        data=g.verify(limit=int(limit))
    finally:
        g.geometry_slices=old
    assert data is not False
    print('PASS lower',R,end,left,right,width,cut,rate,*data[:2],flush=True)
    return data


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    assert 6<=len(sys.argv)-1<=8
    g.table()
    sector(*sys.argv[1:])
