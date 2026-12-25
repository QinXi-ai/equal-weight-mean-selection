"""Find conditional matrix and rotation parameters by a finite-grid NLP."""
import numpy as np
from scipy.optimize import minimize
from finite_bridge_pad_cov import rotate


def tune(V,h,B,X,k,T,n,js,update,rotations=False,detail=False):
    center=k*(h@X)
    J=len(js)
    states=[(*update(j),min(n-j,T-1)) for j in js]
    if min(x[2] for x in states)<2:return
    offsets=np.array(js)-center
    grid=V[:,::max(1,V.shape[1]//15)]
    if not np.array_equal(grid[:,-1],V[:,-1]):grid=np.column_stack((grid,V[:,-1]))
    h2=np.array([x[0] for x in states])
    B2=np.array([x[1] for x in states])
    L=np.array([x[2] for x in states],float)
    D=T*(L-1)/(L*(T-1))
    coeff=T/L[:,None]
    U=coeff*(h2@grid)
    def evaluate(y):
        margin,s,x,z=y[:4]
        params=y[4:].reshape((J,-1))
        A=(B2*(1+s*offsets*.05)[:,None,None]+
           np.array([[0,x*.01],[x*.01,z*.10]])*offsets[:,None,None])
        C=(A-(1-D)[:,None,None]*h2[:,None,:]*h2[:,:,None])/D[:,None,None]
        b=np.sqrt(np.maximum(1.e-8,C[:,1,1]))
        a=C[:,0,1]/b
        sq=a*a-C[:,0,0]
        W=coeff*(a[:,None]*grid[0]+b[:,None]*grid[1])
        Z=coeff*np.sqrt(np.maximum(1.e-8,sq))[:,None]*grid[0]
        extra=(params[:,3,None],params[:,4,None],params[:,5,None]) if rotations else ()
        branches=rotate(U,W,Z,params[:,0,None],*extra)
        out=[sq*100-1.e-5,C[:,1,1]-1.e-5]
        for i,(p,c) in enumerate(branches):
            cap=(params[:,i+1]/L)[:,None]
            den=np.maximum(1.e-12,p*(1-p)+c*c)
            q=c*c/den
            r=c/den
            b=1-2*((L[:,None]-1)*cap+q)
            # (1-2*S)+sqrt(1-r^2)>=0, using the equivalent squared
            # inequality when S>=1/2.
            out.extend(((p-c)/grid[0],(p+c)/grid[0],1-p-c,1-p+c,
                        L[:,None]*(cap-q),1-r*r-np.minimum(0,b)**2))
        return np.concatenate([x.ravel() for x in out])-margin
    bounds=[(-1,.02),(-5,4),(-6,6),(-5,5)]
    init=[-.01,-1.,0.,0.]
    for j in js:
        bounds.extend([(-.85,.95),(.08,.99999),(.08,.99999)])
        init.extend([.22,.84,.84])
        if rotations:
            bounds.extend([(-.75,.75),(.45,2.3),(-.65,.65)])
            init.extend([0.,1.,0.])
    result=minimize(lambda y:-y[0],init,bounds=bounds,
                    constraints=[{'type':'ineq','fun':evaluate}],method='SLSQP',
                    options={'maxiter':80,'ftol':1.e-8})
    y=result.x
    return float(y[0]+min(0,min(evaluate(y)))),y,result.nit


def search(V,h,B,X,k,T,n,opts,update):
    from finite_bridge_pad_cov import decompose,quality
    for rotations in (False,True):
        for js in opts[:3]:
            res=tune(V,h,B,X,k,T,n,js,update,rotations)
            if res is None or res[0]<.000025:continue
            y=res[1]
            s,x,z=[round(a*b,8) for a,b in zip(y[1:4],(.05,.01,.10))]
            center=k*h@X
            rows=[]
            for j,pars in zip(js,y[4:].reshape((len(js),-1))):
                r=j-center
                L=min(n-j,T-1)
                hh,BB=update(j)
                if 1+s*r<=0:break
                data=decompose(V,hh,BB*(1+s*r)+r*np.array([[0,x],[x,z]]),T,L)
                if data is None:break
                leaf=(L,float(pars[0]),*map(float,pars[3:]))
                if max(float(quality(a,b,L)) for a,b in rotate(*data,*leaf[1:]))>-.000008:break
                rows.append((j,leaf,s,x,z))
            else:return tuple(rows)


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
    for k in (1,2):
        opts,update=solve_layer(h,B,X,k)
        for rotation in (False,True):
            value,y,it=tune(V,h,B,X,k,m-k,n,opts[0],update,rotation)
            print(d,n,add,dt,du,shift,k,rotation,it,round(value,8),
                  ' '.join(map(str,np.round(y,6))),flush=True)


if __name__=='__main__':
    import sys
    for case in sys.argv[1:]:probe(*map(int,case.split(',')))
