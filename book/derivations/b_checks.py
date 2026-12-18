import sympy as sp
t,p,al,be,m,C=sp.symbols('t p alpha beta m C',positive=True)
a=t**p; H=sp.diff(a,t)/a
eps=be/t**2; V=3*al/t**2   # V = 3 alpha / phi^2, units 8 pi G = 1
sol=sp.solve([sp.diff(eps,t)+3*H*eps+sp.diff(V,t), 3*H**2-eps-V],[al,be],dict=True)
print('scale-free power law:',sol)
print('accel eq check:',[sp.simplify(2*sp.diff(a,t,2)/a+H**2-V.subs(s)) for s in sol])
# quadratic potential in matter era
a2=t**sp.Rational(2,3); V2=m**2*t**2/2
eps2=(C-sp.integrate(a2**3*sp.diff(V2,t),t))/a2**3
print('quadratic: eps =',sp.simplify(eps2))
