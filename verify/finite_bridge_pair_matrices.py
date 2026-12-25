"""Search affine matrix perturbations for a final group of exceptional labels."""
import numpy as np
from finite_bridge_pair_precision import sweep


def matrix(V,h,B,X,k,T,n,opts,update,details=False):
    center=k*(h@X)
    top=None
    base=np.array([-1/n,0.,0.])
    radius=np.array([.025,.016,.12])
    steps=np.array([(a,b,c) for a in (-1,-.5,0,.5,1)
                    for b in (-1,-.5,0,.5,1) for c in (-1,0,1)])
    grid=V[:,::max(1,V.shape[1]//16)]
    if not np.array_equal(grid[:,-1],V[:,-1]):grid=np.column_stack((grid,V[:,-1]))
    for it in range(6 if k<=2 else 4):
        slopes,cross,b22=(base+steps*radius).T
        cache={}
        current=None
        for js in opts[:6]:
            for j in js:
                if j in cache:continue
                hh,BB=update(j)
                L=min(T-1,n-j)
                if L<2:return
                r=j-center
                cache[j]=sweep(grid,hh,BB,T,L,1+slopes*r,(0,cross*r,b22*r))
            total=np.maximum.reduce([cache[j] for j in js])
            i=int(np.argmin(total))
            row=(float(total[i]),(float(slopes[i]),float(cross[i]),float(b22[i])),js)
            if current is None or row[0]<current[0]:current=row
            if current[0]<-.0007:break
        if current is None:break
        if top is None or current[0]<top[0]:top=current
        if top[0]<-.0007 or (it==1 and top[0]>.04):break
        base=np.asarray(top[1])
        radius*=np.array([.35,.35,.55])
    if details:return top
    if not top or top[0]>-.00007:return
    from finite_bridge_pair_scan import low
    _,values,js=top
    s,x,z=(round(v,8) for v in values)
    shifts=np.array([[0,x],[x,z]])
    out=[]
    for j in js:
        hh,BB=update(j)
        r=j-center
        part=low(V,hh,BB*(1+s*r)+r*shifts,T,min(T-1,n-j))
        if not part:return
        out.append((j,part,s,x,z))
    return tuple(out)


def probe(d,n,add,dt,du,shift):
    from finite_bridge_pair_limits import setup,variant,hints,pieces,solve_layer
    rec,_,_=setup(d,n)
    z=float(hints()[d,n])-shift/10000
    t=float(rec[5])+dt/1000
    u=t+du/1000
    aa,bb=pieces(t,u,z)
    m,n,t,S,f,p,c,D=variant(rec,u,t,add,aa)
    V=f(np.linspace(1.e-7,t,35))
    h=np.array([1.,0.])
    B=S@S
    X=f(u)*aa
    for k in (1,2,3,8,10,12,14,16):
        data=solve_layer(h,B,X,k)
        if not data:break
        best=matrix(V,h,B,X,k,m-k,n,*data,True)
        print(d,n,add,dt,du,shift,k,best,flush=True)


if __name__=='__main__':
    import sys
    for case in sys.argv[1:]:probe(*map(int,case.split(',')))
