"""Small deterministic sample of full R6 boxes; for diagnostics only."""
import sys
from anchor_rational import F
import review_band6_joint as joint
import review_band6_axis as runner
g=runner.g
points=[
 ('1.0932621','1.0932681','.2659143','.2659176','.96875','.9687576'),
 ('1.241545','1.241558','.291693','.291695','.933594','.933601'),
 ('1.12','1.12001','.28','.28001','.8','.80001'),
 ('1.3','1.30001','.27','.27001','.90','.90001'),
 ('1.28','1.28001','.21','.21001','.93','.93001'),
 ('1.00','1.00001','.25','.25001','.95','.95001'),
 ('.75','.75001','.23','.23001','.65','.65001'),
]


def diag(depth,limit):
    def f(x):
        try:return round(float(x),5)
        except (TypeError,ValueError):return str(x)
    def show(d,keys):
        print(' '.join(k+'='+str(f(d[k])) for k in keys.split() if k in d))
    keys={
      'direct':'m neg omega op yb G GL f c e Z0 Z1 mean_cap w upmass lomass',
      'run':'V P sh db dmin f rr G GL Q W v eps epsA D p Bstar qmin big b2 Lam lower slope sd skew la high',
      'slice0':'la high K1 K2 o a R E X de dp rho k S dy dz rat'
    }
    def onreturn(frame,event,value):
        if event!='return':return
        name=frame.f_code.co_name
        if name in keys and ('Bstar' in frame.f_locals or name!='run'):
            show(frame.f_locals,keys[name])
    for point in points:
        print('\npoint',point)
        values=tuple(map(F,point))
        sys.setprofile(onreturn)
        try:row=g.box(*values,debug=True)
        finally:sys.setprofile(None)
        show(vars(g),'newT newH newG Gmin U Utop H T C ChiHi ChiLo tmin tup b beta sig Gfloor g Tmax emin nexar')
        print('result',row if isinstance(row,str) else {k:f(v) for k,v in row.items()},flush=True)
    return False


def main(program,pars):
    original=runner.axis.verify
    try:
        runner.axis.verify=diag
        program(*pars)
    finally:
        runner.axis.verify=original


if __name__=='__main__':
    assert __debug__
    main(joint.run,sys.argv[1:])
