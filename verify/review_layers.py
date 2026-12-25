"""Independent algebra checks for shifted and residual layer proofs.

This checks identities over rational function fields and a few scalar
comparisons. It does not rerun or import the interval guards.
Use Python with SymPy installed and assertions enabled.
"""
from fractions import Fraction as F
from math import factorial, isqrt

from sympy import cancel, symbols


def ident(tag, lhs, rhs):
    diff = cancel(lhs - rhs)
    if diff != 0:
        raise AssertionError((tag, diff))
    checks.append(tag)


checks = []


def scalar():
    # Precision at the two lower trace bounds.
    def j(S):
        t = F(7, 10) - 1 / S
        return F(14, 15) * t**2 * (F(1, 2) - 3*t/4 + t**2)

    # Direct small-n closure for d >= 27000. No onset estimate is needed.
    b = F(53, 54)
    g = F(1, 52)
    tau = F(1, 27)
    assert F(500, 27000) <= 1-b <= g
    assert (F(1, 2)+g**2) < b*b
    assert 2*(1+g)*tau < F('.076')
    assert 500*g*g/b < F('.19')
    assert 2*b - 2*F('.076') > F('1.8')
    assert j(F('1.8')) > F('.007')
    assert (2*g)**2/(4*b*b*F('.007')) < F('.06')

    b = F(19, 20)
    a = F(9, 10)
    g = (1-b)/a
    assert (F(1, 500)+g*g) < b*b
    assert 4*(1+g)*(1-b) < 1
    assert j(b*500-1) > F('.2')
    # y = sigma/sigma_*, t = y-1/2.
    B = F(3, 2)**3/(4*b*a)
    D = (1-b)**2/(4*b*b*F('.2'))
    t = D*(1+1/(2*a))/a/(4*B-D/a**2)
    assert 4*B>D/a**2 and 0<t<F(1, 2)
    val = B*(1-4*t*t)+D*(1+(t+F(1, 2))/a)**2
    assert val<F('.996')
    print("PASS direct budgets 2 <= n <= 3*d^(2/3)/2, d >= 27000")
    print("direct bound at vertex", val)

    # At n0, exhibit an integer p. At n0-1, even the continuous
    # maximum is at most K-1. Both checks are integer comparisons.
    for K,n0 in [(216000,5567),(27000,1356)]:
        n = n0-1
        assert 2*K >= 3*n and n**3 <= (2*K - 3*n)**2
        p = (n0+isqrt(n0))//2
        assert 2 <= p < n0
        assert (n0-1)*p*(n0-p) > max(0, K-n0-p)**2
        print("PASS onset cutoff", K,n0,"witness",p)


def signs():
    # Max of the two lower bounds for Pr(F>0), split at a=0.77005.
    a = F('.77005')
    p = F('.04058')
    assert 1/(32*a)>p
    assert 3*a*a>1 and (a**3+(1-a)**3)/(15*a)>p
    def tail(t,x,deg=26):
        # pi>3.14. The normal density at x is below phi.
        e=sum((x*x/2)**k/factorial(k) for k in range(18))
        phi=F(1,1)/(F(isqrt((F('6.28')*10**16)//1),10**8)*e)
        assert F('6.28')*phi**2*e**2>=1
        # I_k = C_k I_0 + D_k phi(x), I_deg > 0 gives lower I_0.
        C,D=[1,-x],[0,1]
        for k in range(2,deg+1):
            C.append((k-1)*C[-2]-x*C[-1])
            D.append((k-1)*D[-2]-x*D[-1])
        assert C[deg]>0>D[deg] and C[3]<0<D[3]
        return 2*(D[3]-C[3]*D[deg]/C[deg])*phi/(t-x)**3

    pairs = [('2.8','1.8','2.8','1.8'),('3.1','2.2','2.64','1.6'),
             ('3.3','2.4','2.6','1.5')]
    for ta,xa,tb,xb in pairs:
        ratio=tail(F(ta),F(xa))+tail(F(tb),F(xb))
        assert ratio<p
        print("PASS simultaneous sign caps",ta,tb,"tail <=",
              -int((-ratio*10**8)//1),"/ 1e8")
    # Simpler symmetric verification with the 16th moment.
    x=F('1.8')
    assert 2*tail(F('2.8'),x,16)<F('.04057')
    for k in range(2,17):
        w=F(2,k)
        for c in [F(0),w]:
            for side in ('left','right'):
                ys=[-1+c+j*w for j in range(k)]
                ys+=[F(-1) if side=='left' else F(1)]
                assert sum(map(abs,ys))<=F((k+1)**2-(1-k%2),2*k)
                assert sum(y*y for y in ys)<=F((k+1)*(k+2),3*k)
    print("PASS moving bins, k=2..16")


def water():
    # Equation for the smaller adjacent-layer root, in normalized coordinates.
    d,n,p,b = symbols('d n p b')
    D = d-2*p+1
    poly = d**2*(p-1)*n*b**2 - d*p*(2*n*(d-p)-D)*b + n*p*(d-p)*(d-p+1)
    q = p**2-d+p*D/(2*n)
    rad = p*D*((d-p)*(1-p/n)+p*D/(4*n**2))
    ident("root", ((1-b)*d*(p-1)-q)**2-rad, (p-1)*poly/n)
    ident("simplex", poly.subs(b,(d+1-n)/d),
          -(n-p)*((d-n-p+1)**2-(n-1)*p*(n-p)))
    r,x,z = symbols('r x z')
    sub = {d:r**3, p:x*r**2, n:r**2/z}
    Db = 1-2*x/r+1/r**3
    ident("scaled center", q.subs(sub)/r**4, x**2-1/r+x*z*Db/(2*r))
    ident("scaled radicand", rad.subs(sub)/r**8,
          x*Db*((1-x/r)*(1-x*z)+x*Db*z**2/(4*r**2)))

    t,l,s,u,v = symbols('t l s u v')
    tau = l*(3-2*l)/(1+2*l)
    eta = tau*(u+2*s)-s
    kap = u-2*eta
    def g(t):
        return (eta-u*t)/(1-2*t)

    ident("l maximum", eta+s,(3-2*l)*(g(l)+s)/2)
    gap = l*(g(l)+s)**2 - t*(g(t)+s)**2
    ident("heterogeneity gap", gap, (u+2*s)**2*(t-l)**2/(1-2*t)**2 *
          (4*l/(1+2*l)**2-t))
    ident("heterogeneity ratio at tau", tau*(g(tau)-g(l))**2,
          gap.subs(t,tau)*(3-2*l)/(1+2*l))
    hline = v*g(v)+(t-v)*(v*g(v)).diff(v)
    deficit = hline-t*g(t)
    ident("tangent",deficit, kap*(t-v)**2/((1-2*v)**2*(1-2*t)))
    ident("residual integral", t*(g(v)-g(t))**2/(eta-g(t)), deficit)
    ident("water factor", t*(g(t)+s)-eta*s/u,
          (eta/u-t)*(u*t/(1-2*t)-s))


def regression():
    T,M,E,s,t,Y,H,b,U,C,y,B = symbols('T M E s t Y H b U C y B')
    P = T-M
    ident("peeling", t*Y**2+(s+t*Y)**2/(P-t)-s**2/P,
          t*P/(P-t)*(Y+s/P)**2)
    V = (b-U)*C
    E = U*y*B
    hs = U*C
    Dc = b-E/hs
    W0 = E/Dc
    dc = s/(P*Dc)
    D0 = M/(b*T*P)+s**2/(b*hs*P**2*Dc)
    L = V-y*B
    den = 1-y*B/(b*C)+2*s/(b*P)+M*L/(b*T*P)+s**2/(b*U*P**2)
    ident("simplified residual variance", (V-W0)/((1+dc)**2+D0*(V-W0)), L/den)
    ident("normalized mass", M*L/(b*T*P)+(M*E*P/T)/(b*U*P**2),
          (U/b)*(M/U)*V/(T*P))
    # Woodbury inversion of the I block directly in two variables:
    # use features [t_i,t_i*Y_i], whose diagonal-normalized Gram is A.
    from sympy import Matrix
    A = Matrix([[M,s],[s,E-s**2/P]])
    # V=bT-beta*T^2-H^2, so beta+H^2/T^2=(bT-V)/T^2
    N = Matrix([[(b*T-V)/T**2,-1/T],[-1/T,1/hs]])
    e = Matrix([V/T,1])
    mat = b*Matrix.eye(2)-A*N
    z = mat.adjugate()*A*e
    ident("two-score covariance determinant", mat.det(), b*b*P/T*den)
    ident("two-score regression", (e.T*z)[0], b*b*P/T*(V*den-L))


def layers():
    T,D,H,G,eta,g,P,mx,a,k,d,x,v,Q = symbols('T D H G eta g P mx a k d x v Q')
    Dp = D-(eta-G)/T
    M = Dp*T*T
    row = (D+G)*T-eta-(T-1)*g
    yi = H*(G-g)
    mx = (P/T**2+Dp*(1+x))/H
    ident("conditional row", P*row+T*yi*(T*mx-P/H), M*(P/T+(G-g)*(1+x)))
    # E[(P_X-1)P_X]=M-v, E[(P_X-1)G'_X]=Q-(H-TG).
    em = ((M-v)/T**2+Dp*(T*(1-G)-1+Q-H+T*G))/H
    ident("mixed edge", M/(H*T)-em,Dp*(1-Q/H)+v/(H*T**2))
    p,eps,s = symbols('p eps s')
    k1 = (1-eps/(2*p))/(p-eps-s)
    k2 = (1+eps**2/(4*p*(p-eps)))/p*(p-eps)/(p-eps-s)
    ident("K1", k1, (1+(p+s)/(p-eps-s))/(2*p))
    ident("K2", k2, (1-eps/(2*p))**2/(p-eps-s))
    ident("K2 eps derivative", k2.diff(eps),
          (1-eps/(2*p))*(eps/2+s)/(p*(p-eps-s)**2))
    ident("K2 p derivative", k2.diff(p),
          -(1-eps/(2*p))*(2*p**2-3*eps*p+2*eps**2+2*eps*s)
          /(2*p**2*(p-eps-s)**2))
    # The sign displacement across an integer is exact before adding noise.
    h,w,r = symbols('h w r')
    for z in [-1,1]:
        val = sum((1+j*w)/2*z*j*(r+z*h*(j-w)) for j in [-1,1])
        ident("crossing "+str(z),val-r**2,h*(1-w**2)+z*w*r-r**2)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    scalar()
    signs()
    water()
    regression()
    layers()
    print("PASS symbolic identities",len(checks))
