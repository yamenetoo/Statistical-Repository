"""Regenerate all publication figures from equations and the Monte Carlo CSV."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter, LogLocator
from scipy.integrate import quad
from scipy.special import zeta
from scipy.stats import weibull_min
import mpmath as mp
R=Path(__file__).resolve().parents[1]
(R/'figures').mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral','DejaVu Serif'],'mathtext.fontset':'stix','font.size':10,'axes.labelsize':10,'axes.titlesize':10,'legend.fontsize':8.6,'xtick.labelsize':9,'ytick.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'lines.linewidth':1.65,'pdf.fonttype':42,'ps.fonttype':42,'savefig.dpi':350})
blue='#0072B2'; orange='#D55E00'; green='#009E73'; purple='#8C559E'; gray='#555555'
cols=[blue,orange,green,purple]
def P(u,a): return u**a
def S(u,b):
    with np.errstate(divide='ignore'): return -np.expm1(b*np.log1p(-u))
def word(u,w):
    for t,a in w: u=P(u,a) if t=='P' else S(u,a)
    return u
def fig(n=2): return plt.subplots(1,n,figsize=(6.55,2.2),layout='constrained')
def panel(ax,lab): ax.text(.015,.98,lab,transform=ax.transAxes,ha='left',va='top',fontweight='bold',fontsize=10)
def save(f,name):
    f.savefig(R/'figures'/f'{name}.pdf',bbox_inches='tight',pad_inches=.05)
    f.savefig(R/'figures'/f'{name}.png',bbox_inches='tight',pad_inches=.05)
    plt.close(f)
# Fig. 1: endpoint correction slopes with arbitrary real exponents.
mp.mp.dps=75
w1=[('P',mp.mpf('1.4')),('S',mp.mpf('2.3')),('P',mp.mpf('1.7'))]
w2=[('S',mp.mpf('1.8')),('P',mp.mpf('2.1')),('S',mp.mpf('1.3'))]
def lead(w):
    C=A=mp.mpf(1)
    for t,a in w:
        if t=='P': C,A=C**a,A*a
        else: C*=a
    return C,A
def correction(w,us):
    C,A=lead(w); out=[]
    for u in us:
        x=mp.mpf(str(u)); t=x
        for k,a in w: t=t**a if k=='P' else -mp.expm1(a*mp.log1p(-t))
        out.append(float(abs(t/(C*x**A)-1)))
    return np.array(out)
us=np.logspace(-7,-1.2,110)
f,axs=fig()
for i,(w,lab) in enumerate([(w1,r'$P_{1.7}\circ S_{2.3}\circ P_{1.4}$'),(w2,r'$S_{1.3}\circ P_{2.1}\circ S_{1.8}$')]):
    for j,ax in enumerate(axs):
        ww=w if j==0 else [('S' if t=='P' else 'P',a) for t,a in w]
        v=correction(ww,us); delta=float(ww[0][1]) if ww[0][0]=='P' else 1.
        ax.loglog(us,v,color=cols[i],label=lab if j==0 else None)
        idx=19; ax.loglog(us[:55],v[idx]*(us[:55]/us[idx])**delta,'--',color=cols[i],lw=.95)
        ax.text(us[34],v[34]*(2.2 if i==0 else .44),fr'$\delta={delta:g}$',color=cols[i],fontsize=9)
for j,ax in enumerate(axs):
    panel(ax,'(a)' if j==0 else '(b)'); ax.set_xlabel(r'$u$'); ax.set_ylabel(r'$|T(u)/(Cu^A)-1|$' if j==0 else r'$|\widetilde T(u)/(Cu^A)-1|$'); ax.grid(True,which='major',alpha=.15)
axs[0].legend(loc='lower right',frameon=False,fontsize=7.6)
save(f,'endpoint')
# Fig. 2: reliability reduction and ordering. Original and reduced paths are exact.
u=np.linspace(0,1,1601)
original=[('P',2),('P',3),('S',2),('S',4),('P',5)]
reduced=[('P',6),('S',8),('P',5)]
reordered=[('P',5),('S',8),('P',6)]
t=word(u,reduced); alt=word(u,reordered)
f,axs=fig()
ax=axs[0]; ax.plot(u,t,color=blue,lw=2.3,label='Reduced (3 stages)'); ax.plot(u,word(u,original),'--',color='black',lw=1.1,label='Original (5 stages)'); ax.plot(u,alt,color=orange,ls='-.',label='Reordered (same powers)'); ax.set(xlabel='Component reliability $u$',ylabel='System reliability'); ax.legend(loc='upper left',bbox_to_anchor=(0,.86),frameon=False,fontsize=8); panel(ax,'(a)')
ax=axs[1]; ax.plot(u,np.abs(t-alt),color=orange); ax.plot(u,np.abs(t-word(u,original)),':',color=gray,label='Original vs reduced'); ax.set(xlabel='Component reliability $u$',ylabel='Absolute difference'); ax.legend(loc='upper left',bbox_to_anchor=(0,.85),frameon=False,fontsize=8); panel(ax,'(b)')
for ax in axs: ax.grid(alpha=.15); ax.set_xlim(0,1)
save(f,'reliability')
# Fig. 3: near-identity CDFs and local chi-square coefficient.
f,axs=fig(); ax=axs[0]
ax.plot(u,u**6,'--',color=gray,label=r'$T_0$ (depth 1)')
for eta,col in zip([.5,.1,.02],cols): ax.plot(u,S(u**3,1+eta)**2,color=col,label=fr'$\eta={eta:g}$')
ax.set(xlabel='$u$',ylabel=r'$T_\eta(u)$'); ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(0,.87),fontsize=8); panel(ax,'(a)')
eta=np.logspace(-4,0,85)
def chi(e):
    b=1+e
    def fn(v):
        q=b*np.exp(e*np.log1p(-v))*S(v,b)/v
        return 2*v*((q-1)/e)**2
    return quad(fn,0,1,epsabs=2e-9,epsrel=2e-9)[0]
vals=np.array([chi(e) for e in eta]); coeff=4*zeta(3)-3
ax=axs[1]; ax.semilogx(eta,vals,color=blue,label='Numerical quadrature'); ax.axhline(coeff,ls='--',color=orange,label=r'$4\zeta(3)-3$'); ax.set(xlabel=r'$\eta$',ylabel=r'$\chi^2(\mu_\eta\Vert\mu_0)/\eta^2$'); ax.legend(frameon=False,loc='lower left',fontsize=8); panel(ax,'(b)');
for ax in axs: ax.grid(alpha=.15)
save(f,'resolution')
np.savetxt(R/'results'/'chi_square_limit.csv',np.c_[eta,vals],delimiter=',',header='eta,chi_square_over_eta_squared',comments='')
# Fig. 4: actual simulation output with Wilson intervals and coverage.
with (R/'results'/'monte_carlo.csv').open() as h: rows=list(csv.DictReader(h))
def wilson(k,n):
    p=k/n; z=1.95996398454; d=1+z*z/n; c=(p+z*z/(2*n))/d; h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return p,c-h,c+h
f,axs=fig()
for d in range(4):
    rs=sorted([r for r in rows if int(r['true_depth'])==d],key=lambda r:int(r['n']))
    ns=np.array([int(r['n']) for r in rs]); nrep=np.array([int(r['replications']) for r in rs]); k=np.array([int(r['exact']) for r in rs]); p,lo,hi=wilson(k,nrep)
    axs[0].errorbar(ns,p,yerr=[np.maximum(0,p-lo),np.maximum(0,hi-p)],color=cols[d],marker=['o','s','^','D'][d],ms=4,capsize=2,label=f'Depth {d}',lw=1.25)
    cov=np.array([float(r['coverage']) for r in rs]); p,lo,hi=wilson(np.rint(cov*nrep),nrep)
    axs[1].errorbar(ns,p,yerr=[np.maximum(0,p-lo),np.maximum(0,hi-p)],color=cols[d],marker=['o','s','^','D'][d],ms=4,capsize=2,lw=1.25)
axs[1].axhline(.95,color=gray,ls='--',lw=1,label='Nominal 95%')
for j,ax in enumerate(axs):
    ax.set_xscale('log'); ax.set_xticks([100,500,2000],labels=['100','500','2000']); ax.set_xlabel('Sample size $N$'); ax.yaxis.set_major_formatter(PercentFormatter(1)); ax.grid(alpha=.15); panel(ax,'(a)' if j==0 else '(b)')
axs[0].set_ylabel('Exact recovery'); axs[0].set_ylim(-.04,1.08); axs[0].legend(loc='center left',frameon=False,ncol=1,fontsize=7.5); axs[1].set_ylabel('Lower-bound coverage'); axs[1].set_ylim(.87,1.012); axs[1].legend(loc='lower right',frameon=False,fontsize=8)
save(f,'monte_carlo')
# Supplemental figure: layer-wise CDF and density for fixed Weibull baseline.
x=np.linspace(.001,6,1200); u=weibull_min.cdf(x,1.6,scale=2); density=weibull_min.pdf(x,1.6,scale=2)
f,axs=fig(); axs[0].plot(x,u,ls='--',color=gray,label='Baseline'); axs[1].plot(x,density,ls='--',color=gray)
for j,(t,a) in enumerate([('P',2.),('S',2.5),('P',1.5)]):
    density=density*(a*u**(a-1) if t=='P' else a*(1-u)**(a-1)); u=word(u,[(t,a)]); axs[0].plot(x,u,color=cols[j],label=f'Layer {j+1} ({t})'); axs[1].plot(x,density,color=cols[j])
for j,ax in enumerate(axs): ax.set(xlabel='$x$',ylabel='CDF' if j==0 else 'PDF'); panel(ax,'(a)' if j==0 else '(b)'); ax.grid(alpha=.15)
axs[0].legend(frameon=False,loc='upper left',bbox_to_anchor=(0,.84),fontsize=8)
save(f,'layers')
# Supplemental figure: number of architectures and exact recovery outcomes of depth 3.
f,axs=fig(); d=np.arange(0,13); axs[0].semilogy(d,2**(d+1)-1,'o-',ms=3,color=gray,label='Unrestricted'); axs[0].semilogy(d,1+2*d,'s-',ms=3,color=blue,label='Reduced'); axs[0].set(xlabel='Maximum depth',ylabel='Type sequences'); axs[0].legend(frameon=False,loc='upper left',bbox_to_anchor=(0,.84)); panel(axs[0],'(a)')
rs=sorted([r for r in rows if int(r['true_depth'])==3],key=lambda r:int(r['n'])); ns=[r['n'] for r in rs]; bottom=np.zeros(3)
for lab,col in [('under',orange),('exact',blue),('no_accept',gray)]:
    h=np.array([int(r[lab])/int(r['replications']) for r in rs]); axs[1].bar(ns,h,bottom=bottom,color=col,label=lab.replace('_',' ').capitalize(),width=.58); bottom+=h
axs[1].set(xlabel='Sample size $N$',ylabel='Frequency (true depth 3)'); axs[1].yaxis.set_major_formatter(PercentFormatter(1)); axs[1].legend(frameon=False,loc='lower right',fontsize=8); panel(axs[1],'(b)'); save(f,'search_outcomes')
print('Generated 6 vector figures; local limit:',coeff,'first quadrature:',vals[0])
