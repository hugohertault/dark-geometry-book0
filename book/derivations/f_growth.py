import os, sys
# The companion code (package `darkclock`) is archived on Zenodo, doi:10.5281/zenodo.24877864.
# Point DARKCLOCK_PATH at the folder that contains the package (default: ../../dark-clock).
sys.path.insert(0, os.environ.get('DARKCLOCK_PATH', os.path.join(os.path.dirname(__file__), '..', '..', 'dark-clock')))
FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figs')
import numpy as np, json
from darkclock.mimetic import H_mimetic
from darkclock.growth import grow
from darkclock.constants import C, OMR
from scipy.integrate import cumulative_trapezoid
lna=np.linspace(np.log(1e-8),0,20000); a=np.exp(lna); ob=0.02236; H0R=0.68/C; T0R=1/H0R
rb=ob/C**2*a**-3
h,omc=0.683,0.1197
H=np.sqrt((omc+ob)*a**-3+OMR*a**-4+(h**2-omc-ob-OMR))/C; eps=omc/C**2*a**-3
g=grow(lna,H,eps,rb,np.zeros_like(a))
# Heath integral (no radiation approx): D ∝ H ∫ da/(aH)^3 ; compare at late times relative
m=a>1e-2; aa=a[m]; HH=H[m]
I=cumulative_trapezoid(1/(aa*HH)**3,aa,initial=0)+ (aa[0]/(aa[0]*HH[0])**3)/2.5*1 # small-a matter approx
Dh=HH*I; Dh/=Dh[-1]
dm=g['dm']/g['dm0']
print('LCDM: D_numeric/D_Heath at z=1,0.5:',[float(np.interp(-np.log1p(z),g['lna'],dm)/np.interp(-np.log1p(z),np.log(aa),Dh)) for z in [3,1,0.5]])
def stats(H,eps,dV,lab):
    g=grow(lna,H,eps,rb,dV); x=g['lna']; dm=g['dm']; f=np.gradient(np.log(dm),x)
    mm=lna>=x[0]; Om=(eps[mm]+rb[mm])/H[mm]**2
    Omstd=(omc_/C**2*a[mm]**-3+rb[mm])/H[mm]**2
    out=[]
    for z in [0,0.5,1,2]:
        i=np.argmin(abs(x+np.log1p(z)))
        out.append((z,round(float(f[i]),4),round(float(np.log(f[i])/np.log(Omstd[i])),3),round(float(np.log(f[i])/np.log(Om[i])),3)))
    print(lab,'(z, f, gamma vs CDM-label Om, gamma vs dust Om):',out)
    return g
omc_=omc; stats(H,eps,np.zeros_like(a),'LCDM')
x=[0.12046646525413665,0.38049963911586526,0.3896224815521923,-1.3808234172985494]
Hm,E,V,T=H_mimetic(lna,x[0],lambda tt:(x[1]*H0R**2*(1+np.cos(tt/(x[2]*T0R)+x[3])), -x[1]*H0R**2*np.sin(tt/(x[2]*T0R)+x[3])/(x[2]*T0R)),ob)
omc_=x[0]; stats(Hm,E,np.gradient(V,T),'cosine')
