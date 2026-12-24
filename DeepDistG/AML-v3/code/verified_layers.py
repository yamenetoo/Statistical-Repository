"""Reproducible analytical figure for the fixed Weibull example (no simulated data)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import weibull_min

out=Path(__file__).resolve().parents[1]/'figures'
out.mkdir(exist_ok=True)
x=np.linspace(0,8,2001); u=np.linspace(0,1,1001)
G=weibull_min(1.6,scale=2)
F=[G.cdf(x)]; f=[G.pdf(x)]; T=[u]
for kind,a in [('P',2.),('S',2.5),('P',1.5)]:
    p=F[-1]; t=T[-1]
    if kind=='P':
        F.append(p**a); f.append(f[-1]*a*p**(a-1)); T.append(t**a)
    else:
        with np.errstate(divide='ignore'):
            F.append(-np.expm1(a*np.log1p(-p))); T.append(-np.expm1(a*np.log1p(-t)))
        f.append(f[-1]*a*(1-p)**(a-1))
assert np.all(F[1]<=F[0]+1e-14) and np.all(F[2]>=F[1]-1e-14) and np.all(F[3]<=F[2]+1e-14)
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'stix','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.linewidth':.8})
fig=plt.figure(figsize=(10.2,6.6),layout='constrained'); gs=fig.add_gridspec(2,3,height_ratios=[.55,1.9]); ax=fig.add_subplot(gs[0,:]); ax.axis('off')
labels=[r'$H_0=G$',r'$H_1=P_2(H_0)$',r'$H_2=S_{2.5}(H_1)$',r'$H_3=P_{1.5}(H_2)$']
sub=['Weibull(1.6, 2)','Power','Survival power','Power']
colors=['#555555','#0072B2','#D55E00','#009E73']; styles=['--','-.',':','-']
for j,(lab,s,c) in enumerate(zip(labels,sub,colors)):
    xx=.125+j*.25
    ax.text(xx,.58,lab+'\n'+s,ha='center',va='center',fontsize=12,color=c,bbox=dict(boxstyle='round,pad=.55',fc='white',ec=c,lw=1.5),transform=ax.transAxes)
    if j<3: ax.annotate('',xy=(xx+.155,.58),xytext=(xx+.103,.58),xycoords='axes fraction',arrowprops=dict(arrowstyle='->',lw=1.2,color='#555555'))
ax.text(.5,.04,r'$H_3(x)=\left[1-\left(1-G(x)^2\right)^{2.5}\right]^{1.5}$',transform=ax.transAxes,ha='center',fontsize=13)
for i,(ys,xx,yl,title) in enumerate([(T,u,r'$T_j(u)$','Probability-scale maps'),(F,x,r'$H_j(x)$','Cumulative distributions'),(f,x,r'$h_j(x)$','Probability densities')]):
    a=fig.add_subplot(gs[1,i]);
    for j,y in enumerate(ys): a.plot(xx,y,color=colors[j],ls=styles[j],lw=2 if j==3 else 1.7,label=fr'Layer {j}' if j else 'Baseline')
    a.set(xlabel='$u$' if i==0 else '$x$',ylabel=yl,title=f'({chr(97+i)}) {title}',xlim=(0,1) if i==0 else (0,7)); a.grid(alpha=.15)
    if i<2: a.set_ylim(0,1.03)
    else: a.set_ylim(bottom=0)
    if i==0: a.legend(loc='upper left',fontsize=9,frameon=False)
fig.suptitle('Layerwise composition of probability transformations',fontsize=16,fontweight='semibold')
for suffix in ['png','pdf']:
    fig.savefig(out/f'verified_layers.{suffix}',dpi=320,bbox_inches='tight',pad_inches=.1)
