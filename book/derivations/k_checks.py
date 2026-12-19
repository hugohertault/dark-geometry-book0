"""Independent consistency tests for Book Zero. No observational likelihood is fitted.
Run python3 k_checks.py (numpy, scipy). All masses in solar masses/h where specified.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar
from math import pi, sin, cos, sqrt
ob=0.02236
orr=2.4728e-5*(1+0.2271*3.044)
# H in units of 100 km/s/Mpc. Time in units of its inverse.
t100=3.085677581491367e19/100/(365.25*86400*1e9)
wc,A,f,th=0.12046646525413665,0.38049963911586526,0.3896224815521923,-1.3808234172985494
A*=0.68**2
f/=0.68
def potential(t):
    return A*(1+np.cos(t/f+th)), -A*np.sin(t/f+th)/f
def rhs(x,v):
    a=np.exp(x)
    t,y=v
    V,dV=potential(t)
    H=np.sqrt(orr*a**-4+(ob+y)*a**-3+V)
    return np.array([1,-dV*a**3])/H
def run(method,rtol):
    ai=1e-8
    r=solve_ivp(rhs,(np.log(ai),np.log(2.5)),(ai**2/(2*np.sqrt(orr)),wc),
        method=method,dense_output=True,rtol=rtol,atol=rtol*0.002,max_step=0.025)
    assert r.success
    return r.sol
sol=run('DOP853',2.e-12)
grid=np.linspace(-17,np.log(2.5),1001)
err=np.max(abs(sol(grid)-run('RK45',5.e-11)(grid)))
assert err<1e-8
print('Cosine integration, max absolute difference (t,y) in code units',err)
def cos_values(a):
    t,y=sol(np.log(a))
    V,dV=potential(t)
    e=y*a**-3
    T=orr*a**-4+(ob+y)*a**-3+V
    return np.array([y/wc,-V/((y-wc)*a**-3+V),-V/(e+V),(e+V)/T,e/T,sqrt(T),t*t100,
                     ((ob+y)*a**-3+2*orr*a**-4-2*V)/(2*T)])
print('z   epsilon/rho_c  w_DE   w_phi   Omega_dark  epsilon/total  H/100  age(Gyr)  q')
for z in [2,1,.63,.5,.3,0]:
    print(z,*np.round(cos_values(1/(1+z)),6))
now=cos_values(1)
am=brentq(lambda a: sol(np.log(a))[0]+th*f,.35,.85)
ac=brentq(lambda a:sol(np.log(a))[1]-wc,am,1)
ae=brentq(lambda a:sol(np.log(a))[1],1,2.5)
aq=brentq(lambda a:cos_values(a)[7],1,1.8)
print('cosine peak z, age, y/wc',1/am-1,-f*th*t100,cos_values(am)[0])
print('cosine crossing z',1/ac-1,'V0/critical',A/now[5]**2)
print('future: end of acceleration (Gyr from now), V=0 (age), E=0 (a, Gyr from now)',
      cos_values(aq)[6]-now[6],(pi-th)*f*t100,ae,cos_values(ae)[6]-now[6])
assert am<ac<1<aq<ae
h,oc,w0,wa=.67760,.12083,-.84942,-.56058
def cpl(z):
    a=1/(1+z)
    w=w0+wa*(1-a)
    de=(h*h-oc-ob-orr)*a**(-3*(1+w0+wa))*np.exp(-3*wa*(1-a))
    V=-w*de
    e=oc*a**-3+(1+w)*de
    T=(oc+ob)*a**-3+orr*a**-4+de
    return np.array([V/h**2,e*a**3/oc,e/T,(ob*a**-3+e+4*V)/(10*T),w])
print('CPL z   V/critical   epsilon/rho_c   epsilon/total   trace ratio   w')
for z in [3,1,.783,.5,.367,.2,0]:
    print(z,*np.round(cpl(z),6))
zm=minimize_scalar(lambda z:-cpl(z)[0],bounds=(0,2),method='bounded').x
zc=brentq(lambda z:cpl(z)[-1]+1,0,1)
print('CPL z_peak, z_cross, growth since min',zm,zc,cpl(0)[1]/cpl(zm)[1]-1)
assert abs(zm-.783)<.002 and abs(zc-.367)<.002
print('CPL max I, z', (r:=minimize_scalar(lambda z:-cpl(z)[3],bounds=(-.5,.2),method='bounded')).fun*(-1),r.x)
print('CPL epsilon/total at z=1e5',cpl(1e5)[2])
# Direct numerical integration of the conformal Killing weight on a closed cap.
def KS(d,u): # K_Lambda / S_BH, includes the surface gravity normalisation
    return (d-1)*(d-2)/2*quad(lambda x:(cos(x)-cos(u))*sin(x)**(d-2),0,u)[0]/sin(u)**(d-1)
def smarr(d,u):
    v=quad(lambda x:sin(x)**(d-2),0,u)[0]
    return 1-(d-1)*cos(u)*v/sin(u)**(d-1)
for d in range(3,8):
    for u in [.2,.7,1.3,pi/2]:
        assert abs(2*KS(d,u)/(d-2)-smarr(d,u))<1e-12
    assert abs(2*KS(d,pi/2)/(d-2)-1)<1e-12
    k0=KS(d,1.15)
    for x in [1e-2,1e-3,1e-4]:
        limit=k0*(np.cosh(x)**d-1)/(np.cosh(x)**(d-2)-1)
        assert abs(limit-d*k0/(d-2))<2*x*x+1e-7
def ratio_edge(u):
    dx=1e-5
    return (KS(4,u+dx)*sin(u+dx)**2-KS(4,u-dx)*sin(u-dx)**2)/(sin(u+dx)**2-sin(u-dx)**2)
rc=sin(brentq(lambda x:2*KS(4,x)-1,.3,1.55))
re=sin(brentq(lambda x:ratio_edge(x)-1,.3,1.55))
print('Smarr D=3..7 OK. Radius at ratio one, comoving limit and displaced edge',rc,re)
assert abs(rc-.955979415)<2e-8 and abs(re-.877004102)<2e-8
print('Numerology, km/s/Mpc',sqrt(pi/(1.5*3**256))/5.391247e-44*3.085677581491367e19)
# Linear modes. Integrate q_m=a^3 delta_rho and the perturbation of the expansion,
# using scaled densities. No time derivatives of the transfer rate are needed.
def bg(x,model):
    a=np.exp(x)
    if model=='LCDM':
        cc=.11968
        e=cc*a**-3
        hsq=(cc+ob)*a**-3+orr*a**-4+.68311**2-cc-ob-orr
        u=0
    elif 'CPL' in model:
        cc=oc
        v,ratio,_,_,w=cpl(1/a-1)
        e=ratio*cc*a**-3
        hsq=(ob+ratio*cc)*a**-3+orr*a**-4+v*h*h
        u=(3*w*(1+w)+a*wa)*(-v*h*h/w)
    else:
        cc=wc
        t,y=sol(x)
        V,dV=potential(t)
        e=y*a**-3
        hsq=(ob+y)*a**-3+orr*a**-4+V
        u=dV/np.sqrt(hsq)
    if 'twin' in model:
        e=cc*a**-3
        u=0
    return sqrt(hsq),ob+a**3*e,u*a**3
zs=np.array([0,.3,.5,1,.15,.38,.51,.70,.85,1.48])
out={}
for model in ['LCDM','CPL twin','CPL','cos twin','cos']:
    def deriv(x,state):
        d,b=state
        H,Y,_=bg(x,model)
        return -Y*b/H,-2*b-1.5*d*np.exp(-3*x)/H
    xi=np.log(1e-2)
    H,Y,_=bg(xi,model)
    r=solve_ivp(deriv,(xi,0),(Y*.01,-H*.01),dense_output=True,rtol=1e-11,atol=1e-13,method='DOP853')
    assert r.success
    X=-np.log1p(zs)
    d,b=r.sol(X)
    H,Y,U=np.array([bg(x,model) for x in X]).T
    dm=d/Y
    if model=='LCDM': coeff=.811/dm[0]
    vel=-coeff*b/H
    out[model]=(d,vel)
    chi2=sum(((vel[4:]-[.53,.500,.455,.448,.315,.462])/[.16,.047,.039,.043,.095,.045])**2)
    print(model,'f(0),sigma8(0),chi2, max vel diff vs LCDM (%)',np.round([(vel[0]/coeff/dm[0]+U[0]/Y[0]),dm[0]*coeff,chi2,100*np.max(abs(vel[4:]/out['LCDM'][1][4:]-1))],5))
    if model in ['CPL','cos']:
        d0,v0=out[model+' twin']
        D=100*(d[:4]/d0[:4]-1)
        print(model,'delta_rho vs twin %, max vel diff %', np.round(D,4),np.max(100*abs(vel[4:]/v0[4:]-1)))
        print('delta_rho vs LCDM %',np.round(100*(d[:4]/out['LCDM'][0][:4]-1),4))
print("95th-percentile length to mass, Omega_m=.3111",4*pi/3*2.775e11*.3111*(.089/2)**3)
# Causal volumes for the flat dust plus Lambda solution.
# Dust + Lambda past light cone or full diamond. Set H_Lambda=1, hence Lambda=3.
from scipy.special import beta,betainc,hyp2f1
def conformal(x,future):
    b=beta(1/6,1/3)/3
    if x<.4:
        past=b*betainc(1/6,1/3,np.tanh(x)**2)
        return b-past if future else past
    y=1/np.cosh(x)**2
    fut=y**(1/3)*hyp2f1(1/3,5/6,4/3,y)
    return fut if future else b-fut
def lc(t,diamond=False):
    def kernel(s):
        a=np.sinh(s)**(2/3)
        chi=conformal(s,True)
        if diamond:
            chi=min(chi,conformal(s,False))
        else:
            chi-=conformal(t,True)
        return 4*pi/3*(a*chi)**3*2/3
    return 3*sqrt(quad(kernel,0,t,epsabs=1e-8,limit=200)[0])
print('past cone (Omega_Lambda, x, Lambda sqrt(V))')
for ol in [.29,.69,.6955,.93]:
    x=np.arctanh(sqrt(ol))
    print(ol,x,lc(x))
print('past at x=.6, 1.2, 2', [lc(x) for x in [.6,1.2,2]])
print('full diamond with cuts', [lc(x,True) for x in [3,6,12,24]])
print('closed unit GM sqrt(Lambda), mu',16/(27*pi*pi),'closure floor',.69*.31**2)
assert 16/(27*pi*pi)<.69*.31**2
# transfer ratios reproduced directly from the printed growth equations
assert np.allclose(100*(out['CPL'][0][:4]/out['CPL twin'][0][:4]-1),[.45,-1.69,-1.73,-1.11],atol=.005)
assert np.allclose(100*(out['cos'][0][:4]/out['cos twin'][0][:4]-1),[.73,-1.43,-1.32,-.65],atol=.005)

# Additional regression checks, thresholds rounded as in the printed tables.
for name,expected in [('CPL',.93722),('cos',.65968)]:
    assert abs(100*np.max(abs(out[name][1][4:]/out[name+' twin'][1][4:]-1))-expected)<1.e-4
assert abs(now[0]-1.453737)<1e-6 and abs(now[6]-13.7132)<1e-4
assert abs(1/am-1-.62735)<1.e-5 and abs(1/ac-1-.31426)<1.e-5
assert abs(ae-2.24575)<1e-5 and abs(cos_values(ae)[6]-now[6]-17.50582)<1e-4
assert abs(lc(24,True)-24.21473)<1e-5
assert abs(lc(1.2)-.743294)<1e-6

# Six fixed-comoving-radius finite differences. Set 8 pi G/3=1 and chi0=1.
m=.11968+ob
v=.68311**2-orr-m
def ball(a):
    # K and S divided by the common factor 8 pi^2/3
    return (m*a+orr+v*a**4)/5,a*a
errs=[]
for a in [1.e-4,1.e-3,.01,.3,1.,3.]:
    dK,dS=np.subtract(ball(a*np.exp(1.e-5)),ball(a*np.exp(-1.e-5)))
    exact=(m/a+4*v*a*a)/10
    errs.append(abs((dK/dS)/exact-1))
print('comoving differentiation at six epochs, max relative residual',max(errs))
assert max(errs)<1.e-6

# Chapter 5: integrate the printed spherical model for the tabulated initial
# overdensities. Stop at the finite radius specified in the chapter.
def shell(model,di):
    xi=np.log(.01)
    Hi,Yi,_=bg(xi,model)
    M0=Yi*(1+di)
    def evolve(x,y):
        # y contains radius, physical radial velocity and mass.
        r,vel,M=y
        H,_,U=bg(x,model)
        a=np.exp(x)
        rad=orr/a**4
        if model=='LCDM':
            acc=v
        elif model=='cos':
            acc=potential(sol(x)[0])[0]
        else:
            pot,_,_,_,w=cpl(1/a-1)
            acc=pot*h*h if model=='CPL' else .5*(1+3*w)*pot*h*h/w
        return vel/H, ((acc-rad)*r-M/(2*r**2))/H,-U*(r/a)**3
    def hit(x,y): return y[0]-1.e-5
    def turn(x,y): return y[1]
    hit.terminal=True
    res=solve_ivp(evolve,(xi,.025),(.01,.01*Hi*(1-di/3),M0),events=(turn,hit),
        method='DOP853',rtol=2e-10,atol=1e-13,max_step=.05)
    assert res.success and len(res.t_events[1])==1
    return np.exp(-res.t_events[1][0])-1,100*(res.y_events[0][0,2]/M0-1),100*(res.y_events[1][0,2]/M0-1)

rows=[(1,.036660,.036311,.036343,-.38,-.52),(.5,.028784,.028504,.028554,-.78,-.93),
    (.3,.025904,.025670,.025730,-1.03,-1.07),(0,.022030,.021836,.021907,-1.43,-.80)]
print('Shell check: target z, recovered z (LCDM, CPL twin, clock), clock mass transfer % at turnaround and collapse')
for z,i,j,k,ta,co in rows:
    r1,r2,r3=shell('LCDM',i),shell('CPL twin',j),shell('CPL',k)
    print(z,*np.round([r1[0],r2[0],*r3],7))
    assert max(abs(u[0]-z) for u in (r1,r2,r3))<6.e-5
    assert abs(r3[1]-ta)<.005 and abs(r3[2]-co)<.005
# Find the corresponding cosine thresholds, starting near the CPL ones.
from scipy.optimize import newton
print('Cosine: target z, initial overdensity, recovered z, turnaround %, collapse %')
for (z,i,j,k,_,_),ta,co in zip(rows,[-.15,-.42,-.63,-1.09],[-.27,-.62,-.79,-.61]):
    d0=newton(lambda di:shell('cos',di)[0]-z,k,x1=1.002*k,tol=1e-10,maxiter=12)
    r0=shell('cos',d0)
    print(z,round(d0,8),*np.round(r0,7))
    assert abs(r0[0]-z)<1.e-6 and abs(r0[1]-ta)<.005 and abs(r0[2]-co)<.005
print('All regression assertions passed.')
