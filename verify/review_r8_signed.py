"""R8 signed displacement. A vanishing budget lower bound imposes no 1/z cut."""
from fractions import Fraction as F
from contextlib import contextmanager
import os
from sys import argv
from pathlib import Path
from json import dump
from types import FunctionType
from review_r8_slope import REPAIRS,imports


def after(self,B0,B1,y0,y1,m0,m,res):
    self.bounds=None
    self.rows=[]
    z,t,sh,neg,omega,op=res
    if m<=0 or B0<=0 or y0<=0 or not g.feed or B1-B0>B1/4:return res
    T,Tp,U,Up,H,G,Gp=g.newT,g.tup,g.U,g.Utop,g.H,g.Gmin,g.newG
    Hp=sqrt(Up*Tp*g.ChiHi) if not g.stx else sqrt(Up*min(Tp*g.ChiHi,g.chiN[1]**2/(4*g.stx)))
    if T>Tp or Hp<H or Gp<G or U>Up:return None
    assert T>m*Up and 0<G and 0<=m0<=m
    c=lo(g.cut*(1-g.fall*y1)*root(max(B0,g.f0**2)))
    C=hi(g.cut*(1-g.fall*y0)*sqrt(max(B1,g.f0**2)))
    A=max(row[-1] for row in g.feed)
    a0=max(g.emin,g.nexar,min(row[-2] for row in g.feed))
    if A<a0:return None
    K=hi(A+g.Scap-(1-g.Scap)*a0)
    D=min(B1,B1+g.quarter-g.defect-min(row[12] for row in g.feed))
    if D<=0:return None
    Q=hi(D/(1+root(1+D/Hp**2)))
    assert c>0 and C>=c and K>0 and A>0
    bound=hi(Up*sqrt(m*y1*B1/(T*(T-Up*m))))
    self.args=(T,Tp,U,Up,H,Hp,G,Gp,m0,m,y1*B1)
    counts['considered']+=1
    for i in range(self.n):
        l,h=((2*i-self.n)*bound/self.n,(2*i+2-self.n)*bound/self.n)
        pair=shift_bound(T,Tp,U,Up,m0,m,c,C,y0*B0,y1*B1,B0,z,neg,A,K,Q,l,h)
        if pair is not None:self.rows.append((l,h,*pair))
    if not self.rows:
        counts['excluded']+=1
        return None
    row=self.reduce(F(0),neg,z)
    if row is None:return None
    n1,z1=row
    if n1<neg:counts['negative']+=1
    if z1<z:counts['residual']+=1
    return z1,t,sh,n1,omega,op


@contextmanager
def install():
    import review_axis_latent as law
    import review_band5_signed as signed
    import review_band5_signed2 as both
    import review_band6_partition as partition
    import review_band5_moment as moment
    import review_band5_weight as weight
    import review_band5_penalty as pen
    g=law.g
    assert g is both.g is signed.g is partition.g is pen.g is weight.g is moment.g
    old=law.costs,law.direct,signed.Post.after
    assert not hasattr(signed,'residual_cost')
    for name in 'signed_cross signed_gain signed_post signed_range radius_bound weight_bounds weight_ratio law_penalty'.split():
        assert not hasattr(g,name)
    try:
        signed.Post.after=FunctionType(after.__code__,vars(signed),after.__name__)
        obj=both.Post(10,old[:2])
        g.signed_post,g.signed_range=obj.after,obj.reduce
        law.costs,law.direct=obj.costs,obj.direct
        g.radius_bound=partition.radius
        signed.residual_cost=moment.residual_cost
        g.weight_bounds=weight.bounds
        # No positive/negative edge subdivision is used on this route.
        g.weight_ratio=lambda *args:g.F(10**5)
        def penalty(B0,B1,y0,y1,m,db,sh):
            span=obj.span or (-g.Utop*sh,g.Utop*sh)
            C=g.tup*g.ChiHi
            return min(db,pen.loss(B0,B1,y0,m,g.b,g.down_top,g.U,g.Utop,g.newT,C,g.defect,*span))
        g.law_penalty=penalty
        yield obj
    finally:
        law.costs,law.direct,signed.Post.after=old
        del g.signed_cross,g.signed_gain,g.signed_post,g.signed_range,g.radius_bound
        del signed.residual_cost,g.weight_bounds,g.weight_ratio,g.law_penalty


def run(engine,names):
    assert engine in ('default','fraction')
    if engine=='fraction':os.environ['COLT_FRACTION']='1'
    import review_r8_direct as direct
    with install():direct.run(engine,names)
    print('PASS R8 signed',names or list(REPAIRS),flush=True)


def recipe(path,engine,*keys):
    assert engine in ('default','fraction')
    names=keys or REPAIRS
    assert len(names)==len(set(names)) and all(k in REPAIRS for k in names)
    jobs=[[f'shm_r8_signed_{engine}_{key}.log',['review_r8_signed.py',engine,key]]
          for key in names]
    files=imports(Path(__file__).name)
    with open(path,'x',encoding='utf-8',newline='\n') as dst:
        dump({'files':files,'jobs':jobs,'parallel':len(jobs)},dst,indent=1)
        dst.write('\n')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1:2]==['recipe']:recipe(*argv[2:])
    else:run(argv[1],argv[2:])

