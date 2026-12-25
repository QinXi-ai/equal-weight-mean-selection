"""Symbolic checks of high-dimensional interfaces not covered by a log comparison.

Uses SymPy only for rational-function identities. Does not call any guard.
"""
from sympy import Rational as Q, cancel, symbols


def check(group, pairs):
    for tag, left, right in pairs:
        discrepancy = cancel(left-right)
        if discrepancy != 0:
            raise ArithmeticError((group, tag, discrepancy))
    print('PASS', group, len(pairs), 'rational identities')
    return len(pairs)


def water():
    D, m, x, k, eta = symbols('D m x k eta')
    q = x*(D-m)/(D-x)
    var = (D+2*q)*m-2*D*q-q*q+D*q*q/x-m*m
    t0, t1, tau = x/(k+2*x), q/(k+2*q), D/(k+2*D)
    gamma = (t0-t1)/(tau-t1)
    p, n, r, s, u, g, t = symbols('p n r s u g t')
    # t'=p/d, p=T', s=sigma, g=g(t'), lambda=s/sigma'.
    lam = s*(n-p)/(p*g)
    frac = (1-lam)*(1-p/n)/(1-(1-lam)*p/n)
    jump = r**3*frac*(1-2*p/r**3)*(g+s)/(u+2*s)
    S = n-p-t
    v, w = symbols('v w')
    return check('equal-profile transfer', [
        ('variance', var, (D-m)*(m-q)),
        ('water', (eta-m)*(D-m)+var, (D-m)*(eta-q)),
        ('mass', (1-gamma)*t1*(D-q), t0*(D-m)),
        ('fraction', (1-frac)*p*(g+s), n*s),
        ('jump', jump/r**2, r*(1-lam)*(1-2*p/r**3)*g/(u+2*s)),
        ('U ratio', (s*S)**2*n/((p+t)*S)/(p*g*g*n/(n-p)),
         lam**2*(1-t/(n-p))/(1+t/p)),
        ('one direction', Q(1,4)*(1-1/(2*v-1)**2)-(1-1/v)/4,
         (v-1)*(4*v-1)/(4*v*(2*v-1)**2)),
        ('derivative', (w*w*(Q(1,2)-3*w/4+w*w)).diff(w),
         w*(1-Q(9,4)*w+4*w*w)),
    ])


def variance():
    t, b, d, j, kappa = symbols('t b d j kappa')
    p = j+1
    factor = d-2*j-1
    quadratic = j*p*(1-2*t)-2*d*b*j*t*(1-2*t)+d*factor*kappa*t*t
    square = j*(d*b*t-p*(1-t))**2/p
    c = d*factor*kappa-j*(d*b-p)**2/p
    V, L, w, a, v, x = symbols('V L w a v x')
    K = Q(43,200)
    q = 1/(4*K)-1
    # Discriminant/4 for V+X^2 = L*(sqrt(1-wV)+sqrt(w)*X)^2.
    discr = L**2*w*(1-w*V)-(1-L*w)*(V-L*(1-w*V))
    A, J, U, Z = symbols('A J U Z')
    return check('variance and interpolation', [
        ('adjacent inequality', quadratic-square, c*t*t),
        ('interpolation', (1-a)*(a+Q(1,2))*(a-Q(1,2))+
         a*(a-Q(1,2))*(a-Q(3,2)), -Q(1,4)+a*(1-a)),
        ('two squares', (1-a)*x*x+a*(x-1+t)**2,
         (x-a*(1-t))**2+a*(1-a)*(1-t)**2),
        ('defect', 1-(1-1/j)*(1-t)**2/(1-2*t),
         1/j-(1-1/j)*t*t/(1-2*t)),
        ('peak discriminant', discr, L-V),
        ('coordinate product', ((A+J)*U/2)**2-(J*U-Z)*(A*U+Z),
         (Z+(A-J)*U/2)**2),
        ('integer near zero', K+q*x*x-(x-x*x), (1+q)*(x-2*K)**2),
        ('integer near half', a*(1-a)+(1-2*a)*v+q*v*v-(a+v-j)*(1-a-v+j),
         (1+q)*(v-j/(1+q))**2+(1-4*K)*j*j+(1-2*a)*j),
        ('integer floor', a*(1-a)-(1-2*a)**2/(4*q)-K,
         (a-2*K)*(1-2*K-a)*(1+q)/q),
    ])


def affine():
    s, f, t, a, V = symbols('s f t a V')
    c = a*s + t*f*(1-s*s)
    law = [(j, (1+j*s)/2, f*(j-s)) for j in (1, -1)]
    var = V-f*f*(1-s*s)
    mean = sum(p*(a+t*z)*j for j,p,z in law)
    second = sum(p*j*(var+z*z) for j,p,z in law)
    mix = sum(p*j*(a*z+t*(var+z*z))/f for j,p,z in law)
    r, u, w, J, h = symbols('r u w J h')
    # Match the first two centered moments using a formal variable w**2=V.
    independent = sum((1+j*c/a)*j*z*(a+t*z)/(4*f)
                      for j in (-1,1) for z in (-w,w))
    # If E u=0 and E[1/(a+u)]<=1/(a-r), divide (J-u)(u+h)^2 by a+u.
    numerator = (J-u)*(u+h)**2
    poly = -u*u+(a+J-2*h)*u+2*h*J-h*h-a*(a+J-2*h)
    rem = (J+a)*(h-a)**2
    moment = poly.subs(u,0)+rem/(a-r)
    return check('harmonic bound and affine layer', [
        ('division', numerator, (a+u)*poly+rem),
        ('optimal harmonic shift', moment.subs(h, (a+J)*r/(J+r)),
         (a+J)*r*J/(J+r)),
        ('first moment', mean, c),
        ('sign-weighted variance', second, s*(V-2*f*f*(1-s*s))),
        ('upper endpoint', mix, a-c*c/a+(t*f*(1-s*s))**2/a+t*V*s/f),
        ('lower endpoint', independent, t*w*w*c/(a*f)),
    ])


def high():
    n, A, b, s, x, y, g = symbols('n A b s x y g')
    T, beta, eta = n-A, b/n, 1-b
    u = 1-beta
    tau = (eta+s)/(u+2*s)
    V = b*T*A/n - (s*A)**2
    p = (1+s)*A
    G = (eta-u*x)/(1-2*x)
    J, W = symbols('J W')
    diff = 4*(J-2)*W*(W-J-1)-J*(J-3)**2
    return check('high-label transfer', [
        ('capacity threshold', diff.subs(W, 3*J/2),
         J*(3*(J-2)**2-(J-3)**2)),
        ('high factorial', p*p-p+V, (u+2*s)*A*(A-tau)),
        ('cross raw', p*x*(1-g)-x*(b-beta*T-s*A*g), A*x*(u-g+s)),
        ('low diagonal', x*(1-G)*(1-2*x)+x*x, b*x-beta*x*x),
        ('high diagonal', (u+2*s)*x*(x-tau)+(1+s)*x*(1-2*x)+x*x,
         b*x-beta*x*x),
        ('ordinary off-diagonal', x*y*(u-g-s)-x*y*(1-g)-x*y*(1-s)+x*y,
         -beta*x*y),
        ('total mean', T-s*A+p, n),
    ])


if __name__ == '__main__':
    total = water()+variance()+affine()+high()
    print("PASS", total, "exact identities")
