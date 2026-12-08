import sympy as sp
N,b=sp.symbols('N beta',positive=True)
a=sp.exp(N)
for nu in [sp.Rational(5,2),-sp.Rational(5,2)]:
    d=a**sp.Rational(-1,4)*sp.besselj(nu,2*sp.sqrt(b*a))
    eq=sp.diff(d,N,2)+sp.diff(d,N)/2+(b*a-sp.Rational(3,2))*d
    print('nu',nu,'residual',sp.simplify(sp.expand_func(eq)))
x=sp.symbols('x',positive=True)
# small-x behaviour of growing solution
d=a**sp.Rational(-1,4)*sp.besselj(sp.Rational(5,2),2*sp.sqrt(b*a))
print(sp.simplify(sp.expand_func(sp.besselj(sp.Rational(5,2),x))))
print('leading small a:',sp.series(sp.expand_func(sp.besselj(sp.Rational(5,2),x)),x,0,4))
import numpy as np
from scipy.optimize import brentq
R=lambda x: 15*(3*np.sin(x)-3*x*np.cos(x)-x**2*np.sin(x))/x**5
xh=brentq(lambda x:R(x)-0.5,0.1,3); print('x_hm =',xh)
h,Om=0.6766,0.3111; H0=h/2997.92458; rho_m=2.775e11*h**2*Om
for gam in [1e-11,1e-10,1e-9]:
    cs=np.sqrt(gam/(2-3*gam))
    out=[]
    for z in [10,6,3]:
        aH=H0*np.sqrt(Om)*(1+z)**0.5
        k=xh*aH/(2*cs); M=4*np.pi/3*rho_m*(np.pi/k)**3*h
        out.append('%.1e'%M)
    print('gamma',gam,'M_hm EdS estimate (z=10,6,3) [Msun/h]:',out)
