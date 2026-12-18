import sympy as sp
r,l=sp.symbols("r ell",positive=True)
for D in [3,4,5,6]:
    den=sp.integrate(r**(D-2),(r,0,l)); print(D,"weight",sp.simplify(sp.integrate((l**2-r**2)/(2*l)*r**(D-2),(r,0,l))/den),"<r^2>",sp.simplify(sp.integrate(r**D,(r,0,l))/den))
# ball volume element ∝ r^{D-2} dr (D-1 spatial dims)
G,rho,p,t=sp.symbols('G rho p t',positive=True)
I=sp.Rational(4,1)*sp.pi/15*G*(3/(8*sp.pi*G*rho))*(rho-3*p)
print('Hubble diamond I =',sp.simplify(I))
# I in terms of q, and monotonicity <=> j >= q(1+2q)
a=sp.Function('a')(t); H=sp.diff(a,t)/a
q=-sp.diff(a,t,2)*a/sp.diff(a,t)**2
j=sp.diff(a,t,3)*a**2/sp.diff(a,t)**3
w=-1-2*sp.diff(H,t)/(3*H**2)
Iw=(1-3*w)/10
print('I - (1-q)/5 =',sp.simplify(Iw-(1-q)/5))
print('dq/dt - H(q+2q^2-j) =',sp.simplify(sp.diff(q,t)-H*(q+2*q**2-j)))
# R l^2/30 with l=1/H
R=6*(sp.diff(H,t)+2*H**2)
print('R/(30H^2) - I =',sp.simplify(R/(30*H**2)-Iw))
