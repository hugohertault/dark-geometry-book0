import sympy as sp
t=sp.symbols('t',positive=True)
V0=sp.symbols('V0',positive=True)
# A6: LCDM closed form with V=V0, eps=C/a^3 : a = A sinh^{2/3}(3/2 sqrt(V0/3)... ) check
A=sp.symbols('A',positive=True)
a=A*sp.sinh(sp.Rational(3,2)*sp.sqrt(V0/3)*t)**sp.Rational(2,3)
H=sp.diff(a,t)/a
eps=3*H**2-V0
print('A6 a^3 eps const:', sp.simplify(sp.diff(eps*a**3,t)))
print('   a^3 eps =', sp.simplify(eps*a**3))
print('   accel eq 2a\'\'/a+H^2-V0 =', sp.simplify(2*sp.diff(a,t,2)/a+H**2-V0))
# A6b: linear potential V=V0+v1 t, eps exact for matter-dominated a~t^(2/3) test of integral formula
v1,C=sp.symbols('v1 C')
a2=t**sp.Rational(2,3)
eps2=(C-sp.integrate(a2**3*v1,t))/a2**3
print('A6b check exchange:', sp.simplify(sp.diff(eps2,t)+3*sp.diff(a2,t)/a2*eps2+v1))
# A10: gamma term minisuperspace
N,aa,phi,lam=[sp.Function(n)(t) for n in ['N','a','phi','lambda']]
g=sp.symbols('gamma')
Vf=sp.Function('V')
d=lambda f,n=1: sp.diff(f,t,n)
box=-(1/(N*aa**3))*d(aa**3*d(phi)/N)
L=-3*aa*d(aa)**2/N + N*aa**3*(lam*(-d(phi)**2/N**2+1) - Vf(phi) + g/2*box**2)
def EL(q):
    return sp.diff(L,q)-d(sp.diff(L,d(q)))+d(sp.diff(L,d(q,2)),2)
def gauge(e):
    e=e.subs(N,1).doit().subs(phi,t).doit()
    e=e.replace(lambda x: isinstance(x,sp.Subs), lambda x: d(Vf(t)))
    return sp.simplify(e)
eN=gauge(EL(N)); ea=gauge(EL(aa))
Hh=d(aa)/aa
# expected (CMV2014): with V, vacuum: accel eq: (2-3g)/2*(2 Hdot+3H^2)= V ... check
res=sp.simplify(ea/(aa**2) - (2-3*g)/2*( 2*d(Hh)+3*Hh**2)*sp.Integer(1) + 3*Vf(t)*0)
print('A10 dela /a^2:', sp.factor(sp.simplify(ea/aa**2)))
print('A10 deltaN /a^3:', sp.simplify(eN/aa**3))
