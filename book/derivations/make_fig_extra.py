import os, sys
# The companion code (package `darkclock`) is archived on Zenodo, doi:10.5281/zenodo.24877864.
# Point DARKCLOCK_PATH at the folder that contains the package (default: ../../dark-clock).
sys.path.insert(0, os.environ.get('DARKCLOCK_PATH', os.path.join(os.path.dirname(__file__), '..', '..', 'dark-clock')))
FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figs')
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from darkclock.mimetic import H_mimetic
from darkclock.constants import C, OMR
B,O,A,G='#257de0','#f47230','#00b894','#6b6b6b'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9c9c9c','axes.grid':True,'grid.color':'#e6e6e6','grid.linewidth':0.6,'lines.linewidth':2})
omc,V0,f,th=0.12046646525413665,0.38049963911586526,0.3896224815521923,-1.3808234172985494
lna=np.linspace(np.log(1e-8),0,40000); ob=0.02236; a=np.exp(lna); H0R=0.68/C; T0R=1/H0R
vf=lambda tt:(V0*H0R**2*(1+np.cos(tt/(f*T0R)+th)), -V0*H0R**2*np.sin(tt/(f*T0R)+th)/(f*T0R))
H,E,V,T=H_mimetic(lna,omc,vf,ob); z=1/a-1; rc=(omc/C**2)*a**-3; rho=H[-1]**2
rde=E+V-rc; wde=-1-np.gradient(np.log(rde),lna)/3; wphi=-V/(E+V)
m=z<3
fig,ax=plt.subplots(1,3,figsize=(7.2,2.5))
ax[0].plot(z[m],V[m]/rho,color=B); ax[0].set_title('(a) potential $V/\\rho_{\\rm crit,0}$',fontsize=9)
ax[1].plot(z[m],E[m]/rc[m],color=O); ax[1].axhline(1,color=G,lw=0.8,ls='--'); ax[1].set_title('(b) dust $\\varepsilon/\\rho_c$',fontsize=9)
ax[2].plot(z[m],wde[m],color=B); ax[2].plot(z[m],wphi[m],color=A); ax[2].axhline(-1,color=G,lw=0.8,ls='--')
ax[2].text(2.9,-1.23,'$w_{\\rm DE}$ (apparent)',color='#333',fontsize=8); ax[2].text(1.6,-0.3,'$w_\\varphi$ (total dark)',color='#333',fontsize=8)
ax[2].set_ylim(-1.25,0.05); ax[2].set_title('(c) equations of state',fontsize=9)
for x in ax: x.axvline(0.63,color=G,lw=0.6,ls=':'); x.set_xlabel('$z$'); x.invert_xaxis()
fig.tight_layout(); fig.savefig(os.path.join(FIGS,'fig9_cosine.pdf'))
# trace ratio of the Hubble diamond, (1-q)/5, across history, LCDM
h=0.683; omc0=0.1197; Om=(omc0+ob)/h**2; Or=OMR/h**2; OL=1-Om-Or
zz=np.logspace(-2,5,800); x=1+zz
E2=Or*x**4+Om*x**3+OL; wt=(Or*x**4/3-OL)/E2; I=(1-3*wt)/10
fig,ax=plt.subplots(figsize=(4.8,2.6))
ax.semilogx(zz,I,color=B); ax.axhline(0.4,color=G,lw=0.8,ls='--'); ax.text(2e4,0.41,'de Sitter value $\\mathcal{I}=2/5$',fontsize=8,color='#333')
ax.axhline(0.1,color=G,lw=0.6,ls=':'); ax.text(3e2,0.11,'matter era $\\mathcal{I}=1/10$',fontsize=8,color='#333')
ax.set_xlabel('redshift $z$'); ax.set_ylabel('$\\mathcal{I}=(1-3w_{\\rm tot})/10$'); ax.invert_xaxis(); ax.set_ylim(-0.01,0.45)
fig.tight_layout(); fig.savefig(os.path.join(FIGS,'fig10_trace_ratio.pdf'))
# density fractions vs a (primer)
aa=np.logspace(-6,0.5,800); E2=Or*aa**-4+Om*aa**-3+OL
fig,ax=plt.subplots(figsize=(4.8,2.6))
for y,c,l,xp in [(Or*aa**-4/E2,O,'radiation',2e-6),(Om*aa**-3/E2,B,'matter',3e-3),(OL/E2,A,'dark energy',0.02)]:
    ax.semilogx(aa,y,color=c); ax.text(xp,0.85 if l!='dark energy' else 0.2,l,fontsize=8,color='#333')
ax.axvline(1,color=G,lw=0.6,ls=':'); ax.text(0.75,1.04,'today',fontsize=8,color='#333')
ax.set_xlabel('scale factor $a$'); ax.set_ylabel('fraction of total density'); ax.set_ylim(0,1.1)
fig.tight_layout(); fig.savefig(os.path.join(FIGS,'fig11_fractions.pdf'))
print('ok')
