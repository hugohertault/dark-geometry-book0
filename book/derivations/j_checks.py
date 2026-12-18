# Checks for Chapter 10: the trace identity for comoving causal diamonds,
# the dark clock in the variable I, and the monotonicity conjecture.
import sympy as sp, numpy as np
from scipy.optimize import brentq

# --- ball moments and weights, D = 3..7
r,l=sp.symbols('r ell',positive=True)
for D in range(3,8):
    r2=sp.integrate(r**D,(r,0,l))/sp.integrate(r**(D-2),(r,0,l))
    w=sp.integrate((l**2-r**2)/(2*l)*r**(D-2),(r,0,l))/sp.integrate(r**(D-2),(r,0,l))
    assert sp.simplify(r2-sp.Rational(D-1,D+1)*l**2)==0 and sp.simplify(w-l/(D+1))==0
print('ball moments: ok for D=3..7')

# --- trace identity dK/dS_BH along the flow of a comoving ball (flat FRW, D dimensions)
D,G,a,chi,w=sp.symbols('D G a chi_0 w',positive=True)
rho=sp.Function('rho')(a)
Vunit=sp.Symbol('Omega',positive=True)             # volume of the unit (D-1)-ball
ell=a*chi; V=Vunit*ell**(D-1); A=(D-1)*V/ell
K=2*sp.pi*rho*V*ell/(D+1); S=A/(4*G)
p=sp.Symbol('p')
dK=sp.diff(K,a).subs(sp.Derivative(rho,a),-(D-1)*(rho+p)/a)
I=sp.simplify(dK/sp.diff(S,a))
target=8*sp.pi*G*ell**2*(rho-(D-1)*p)/((D-2)*(D**2-1))
print('trace identity residual:',sp.simplify(I-target))

# --- Hubble diamond, D = 4: I = (1-3w)/10 = (1-q)/5 ; R = 6(Hdot + 2H^2)
rt,pt=sp.symbols('rho_t p_t')
IH=sp.Rational(4,15)*sp.pi*sp.Rational(3,8)/(sp.pi*rt)*(rt-3*pt)
print('Hubble diamond:',sp.simplify(IH-(1-3*pt/rt)/10))

# --- change of variable V(t) <-> I(t)   (units 3H^2 = rho_tot)
rb,rr,eps,Vv,Iv=sp.symbols('rho_b rho_r epsilon V I')
sol=sp.solve([rb+eps+4*Vv-10*Iv*(rb+rr+eps+Vv)],[Vv],dict=True)
rtot=sp.Symbol('rho_tot')
Vsol=((10*Iv-1)*rtot+rr)/3; esol=((4-10*Iv)*rtot-3*rb-4*rr)/3
print('closure: rho_tot ->',sp.simplify(rb+rr+esol+Vsol-rtot),'  trace ->',sp.simplify(rb+esol+4*Vsol-10*Iv*rtot))
print('eps>=0 bound today (Ob=0.0487, Or=9e-5):',0.4-0.3*0.0487-0.4*9e-5)
print('counterexample Ob=0.05, I=0.39: eps/rho =',((4-3.9)-3*0.05)/3)

# --- extrema of V:  3V'/rho = 10 I' + (10I-1)(10I-4) - 4 Omega_r   (' = d/dln a)
N=sp.Symbol('N'); If=sp.Function('I')(N); rtf=sp.Function('R')(N); rrf=sp.Function('r')(N)
Vf=((10*If-1)*rtf+rrf)/3
dV=sp.diff(Vf,N).subs({sp.Derivative(rtf,N):(10*If-4)*rtf,sp.Derivative(rrf,N):-4*rrf})
print('V prime residual:',sp.simplify(3*dV/rtf-(10*sp.Derivative(If,N)+(10*If-1)*(10*If-4)-4*rrf/rtf)))

# --- jerk identity  qdot = H (q + 2 q^2 - j)
t=sp.Symbol('t'); af=sp.Function('a')(t); H=sp.diff(af,t)/af
q=-sp.diff(af,t,2)*af/sp.diff(af,t)**2; j=sp.diff(af,t,3)*af**2/sp.diff(af,t)**3
print('jerk identity residual:',sp.simplify(sp.diff(q,t)-H*(q+2*q**2-j)))

# --- variance identity 10 I' = L'' = sum Omega_i (s_i - L')^2 + Omega_DE F''
F=sp.Function('F')(N); c3,c4,cd=sp.symbols('c3 c4 cd',positive=True)
rho_i=[c3*sp.exp(-3*N),c4*sp.exp(-4*N),cd*sp.exp(F)]; tot=sum(rho_i); L=sp.log(tot)
slopes=[-3,-4,sp.diff(F,N)]
rhs=sum(ri/tot*(si-sp.diff(L,N))**2 for ri,si in zip(rho_i,slopes))+rho_i[2]/tot*sp.diff(F,N,2)
print('variance identity residual:',sp.simplify(sp.diff(L,N,2)-rhs))

# --- de Sitter: closed slicing, static patch, flat slicing
J=lambda th: th/2-np.sin(2*th)/4
Iclosed=lambda th: 2-6*J(th)/(np.tan(th)*np.sin(th)**2)
Istatic=lambda th: -0.5+3*J(th)/(2*np.sin(th)**3*np.cos(th))
print('closed slicing: I=1 at ell/L =',np.sin(brentq(lambda x:Iclosed(x)-1,0.3,1.5)),'  I(horizon) ->',Iclosed(np.pi/2-1e-9))
print('static patch:   I=1 at ell/L =',np.sin(brentq(lambda x:Istatic(x)-1,0.3,1.5)))
print('small balls: I/(2/5 sin^2) ->',Iclosed(1e-2)/(0.4*np.sin(1e-2)**2),Istatic(1e-2)/(0.4*np.sin(1e-2)**2))
print('flat slicing: ell/L at I=1 =',np.sqrt(2.5))

# --- mixture: Phi = x^4 + m x - x^2, m = 0.01
xs=sorted(float(sp.re(z)) for z in sp.Poly(4*sp.Symbol('x')**3-2*sp.Symbol('x')+0.01).nroots() if abs(sp.im(z))<1e-12 and sp.re(z)>0)
print('stationary points:',xs,' dust/vacuum at the minimum:',0.01*xs[-1]/xs[-1]**4)

# --- D = 4 box: sqrt(N_vol)/S_BH for a flat diamond of radius ell, one element per Planck 4-volume
print('sqrt(2/(3 pi)) =',np.sqrt(2/(3*np.pi)))

# --- history of I in the best-fitting LCDM and CPL backgrounds
OMG=2.4728e-5*(1+0.2271*3.044); ob=0.02236
def I_of_z(z,h,omc,w0=-1.0,wa=0.0):
    a=1/(1+z); Or=OMG/h**2; Om=(omc+ob)/h**2; Ode=1-Or-Om
    rde=Ode*a**(-3*(1+w0+wa))*np.exp(-3*wa*(1-a)); wde=w0+wa*(1-a)
    rtot=Or*a**-4+Om*a**-3+rde; ptot=Or*a**-4/3+wde*rde
    return (1-3*ptot/rtot)/10
zs=[1100,10,2,1,0.783,0.5,0.2,0,-0.5]
print('z      ',zs)
print('LCDM   ',[round(float(I_of_z(z,0.68311,0.11968)),4) for z in zs])
print('CPL    ',[round(float(I_of_z(z,0.67760,0.12083,-0.84942,-0.56058)),4) for z in zs])
print('CPL maximum near z=-0.044:',round(float(I_of_z(-0.044,0.67760,0.12083,-0.84942,-0.56058)),4))
