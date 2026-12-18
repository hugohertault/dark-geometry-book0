import sympy as sp, numpy as np
t,C,rl=sp.symbols('t C rho_L',positive=True)
HL=sp.sqrt(rl/3); x=sp.Rational(3,2)*HL*t
a=(C/rl)**sp.Rational(1,3)*sp.sinh(x)**sp.Rational(2,3)
H=sp.diff(a,t)/a
print('Omega_L - tanh^2 x =',sp.simplify(rl/(3*H**2)-sp.tanh(x)**2))
print('Friedmann check:',sp.simplify(3*H**2-C/a**3-rl))
a_,H_,k,rm0=sp.symbols('a H k rho_m0',positive=True)
OL=rl/(3*H_**2); Om=rm0/(3*H_**2*a_**3); Ok=k/(a_**2*H_**2)
print('mu =',sp.simplify(OL*Om**2/Ok**3))
print('x0 for Omega_L=0.69:',np.arctanh(np.sqrt(0.69)))
print('mu_obs:',0.69*0.31**2/0.0023**3)
# curvature required by a condition mu = mu_*, with Om + OL + Ok = 1 at Om/OL = 0.31/0.69
def Ok_required(mu, closed):
    r=(mu/(0.69*0.31**2))**(1/3)          # (1 - Ok)/|Ok|
    return -1/(r-1) if closed else 1/(1+r)
print('Ok for mu=4/27 (closed):',Ok_required(4/27,True),' mu=1 open:',Ok_required(1,False),' mu=1 closed:',Ok_required(1,True))
# Einstein static: rho_L = rho_m/2, k/a^2 = rho_m/2 (8piG=1, 3H^2=0): Omega ratios via densities
print('Einstein static mu = rho_L rho_m^2 /(3 (k/a^2))^3 ... =', sp.Rational(1,2)*1/(sp.Rational(3,2))**3)
