"""Run from project root to refresh vector illustrations with the included experiments."""
import os,sys,json
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Rectangle,Circle,Arc,FancyArrowPatch
from scipy.integrate import solve_ivp
D=Path(__file__).resolve().parent
code=D/'experiments'
sys.path.insert(0,str(code/'SOSLab'))
import sos_lab as lab
out=D/'figures'
out.mkdir(exist_ok=True)
f=next((v for v in ['Microsoft YaHei','Noto Sans CJK SC','SimHei','PingFang SC','Arial Unicode MS'] if v in {u.name for u in fm.fontManager.ttflist}),'DejaVu Sans')
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':[f,'DejaVu Sans'],
                     'font.size':10.3,'mathtext.fontset':'stix','axes.unicode_minus':False,
                     'pdf.fonttype':42,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.edgecolor':'#a7b9bf','axes.titleweight':'normal','axes.labelcolor':'#263f51',
                     'xtick.color':'#47616e','ytick.color':'#47616e','text.color':'#19384a',
                     'xtick.labelsize':9,'ytick.labelsize':9,'legend.fontsize':9,'legend.frameon':False,
                     'lines.linewidth':2.1,'axes.linewidth':.7,'axes.grid':True,'axes.axisbelow':True,
                     'grid.color':'#dce5e8','grid.linewidth':.65})
N='#14364a';G='#007C75'; B='#435B9D';O='#BF5728'; pale='#e2f2ef'
def save(name):
    plt.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.05,transparent=True)
    plt.close()
def pair(h=2.68):
    fig,axes=plt.subplots(1,2,figsize=(7.2,h))
    fig.subplots_adjust(wspace=.36)
    return axes
def curve(k,init=(2.4,0),T=6,lim=1e10):
    def fun(t,z):
        q,v=z
        u=np.clip(-k@np.array([q,v,q**3,q*q*v]),-lim,lim)
        return v,q+q**3+u
    return solve_ivp(fun,[0,T],init,t_eval=np.linspace(0,T,701),atol=1e-11,rtol=1e-10)
# A cover drawn from actual closed-loop trajectories.
s=lab.joint()
fig,ax=plt.subplots(figsize=(8.3,4.85))
q,v=np.meshgrid(np.linspace(-2.25,2.25,37),np.linspace(-3.7,3.7,33))
P=np.array(s['P'])
a=q+q**3-s['k'][0]*q-s['k'][1]*v-s['k'][2]*q**3-s['k'][3]*q*q*v
n=np.hypot(v,a)+1.e-9
ax.quiver(q,v,v/n,a/n,angles='xy',scale_units='xy',scale=12,color='#AAC3C9',width=.0019,headwidth=3.3)
ax.contour(q,v,P[0,0]*q*q+2*P[0,1]*q*v+P[1,1]*v*v,levels=[.5,2.,6.,13.,23.,36.],colors='#8ab9b5',linewidths=.83)
for init,col in [((1.8,.6),O),((-1.8,-.6),G),((-.75,3.2),N),((.75,-3.2),B)]:
    y=curve(np.array(s['k']),init).y
    ax.plot(*y,c=col,lw=2.6)
    ax.scatter(*init,s=45,color=col,edgecolors='white',zorder=4)
ax.scatter(0,0,s=52,color=N,edgecolors='white',zorder=6)
ax.set(xlim=(-2.27,2.27),ylim=(-3.72,3.72));ax.axis('off');save('cover')
# 01
a,b=pair()
lam=np.linspace(0,1.5,301);d=np.minimum(lam,1.)
a.plot(lam,1.4+d*d,c=G,label=r'$k_1$');a.plot(lam,2-2*d,c=O,label=r'$k_3$')
a.axvline(1.,ls='--',c=N,lw=1)
a.set(xlim=(0,1.5),ylim=(-.05,2.68),xlabel=r'三次项代价 $\lambda$',ylabel='最优增益')
a.legend(loc='center right')
for k,col,desc in [(1.2,G,'完整反馈'),(0,O,'删除三次项')]:
    t=np.linspace(0,6,601)
    sol=solve_ivp(lambda _,x:-.56*x+(2-k)*x**3-x**5,[0,6],[1.8],t_eval=t,rtol=1e-10,atol=1e-11)
    b.plot(t,sol.y[0],color=col,label=desc)
b.set(xlim=(0,6),ylim=(0,1.9),xlabel=r'时间 $t$',ylabel=r'$x(t)$')
b.legend(loc='center right');save('scalar')
# 02
a,b=pair(2.88)
z=curve(np.array(s['k']))
V=np.einsum('ij,ji->i',z.y.T@P,z.y)
q,v=np.meshgrid(np.linspace(-.6,3,250),np.linspace(-5,1.5,250))
a.contour(q,v,P[0,0]*q*q+2*P[0,1]*q*v+P[1,1]*v*v,levels=[1.,6.,18.,V[0]],colors='#94bbb8',linewidths=.9)
a.plot(*z.y,color=G);a.plot(2.4,0,'o',c=O);a.plot(0,0,'o',c=N)
a.set(xlabel=r'位置 $q$',ylabel=r'速度 $v$',xlim=(-.55,2.85),ylim=(-4.8,1.3))
b.semilogy(z.t,V/V[0],color=G,label=r'$V(t)/V(0)$')
b.semilogy(z.t,np.exp(-z.t),'--',color=O,label=r'$e^{-t}$')
b.set(xlabel=r'时间 $t$',ylabel='归一化函数值',xlim=(0,6));b.legend()
print('02',s['k'],s['P'],s['d'],s['Y0'],s['objective'],z.y.min(axis=1))
save('joint')
# 03
fig,ax=plt.subplots(figsize=(7.3,2.55))
for (a,c,d),color,name,style in zip([(1.5,.25,.5),(3,1,.8),(6,1.6,1.6)],[G,B,O],'ABC',['o','s','^']):
    H=lab.alternating(c,12,8,a,d)['hist']
    print('03',name,H[0],H[-1])
    ax.plot(np.arange(1,13),[h['t'] for h in H],color=color,marker=style,ms=4.3)
    ax.text(12.35,H[-1]['t'],name+'   %.4f'%H[-1]['t'],ha='left',va='center',color=color,fontsize=10)
ax.axhline(4-np.sqrt(7),ls='--',lw=1,c=N,xmax=.85)
ax.text(1.1,1.405,r'$t_\star=4-\sqrt{7}$',size=11,color=N)
ax.set(xlim=(.8,14.8),ylim=(.1,1.55),xticks=range(1,13),xlabel='交替轮次',ylabel=r'下降裕量 $t$')
save('alternation')
# 04
a,b=pair(2.85)
radii=[.6,1.,1.4,1.8,2.2,2.6,3.]
for linear,col,labname in [(True,O,'线性反馈'),(False,G,'三次反馈')]:
    pts=[lab.bounded(r,linear=linear) for r in radii]
    print('04',labname,pts[3],[p['U'] for p in pts])
    a.plot(radii,[p['U'] for p in pts],'-o',ms=4,c=col,label=labname)
    if not linear: k=np.array(pts[3]['k'])
a.set(xlabel=r'设计半径 $R$',ylabel=r'输入上界 $U$',xlim=(.45,3.1));a.legend(loc='upper left')
t=np.linspace(0,2*np.pi,501);q=1.8*np.cos(t);v=1.8*np.sin(t)-q
b.fill(q,v,fc=pale,ec=G,lw=1.4)
for v0,col in [((1.15,-.2),B),((-1.,-.36),O),((.2,-1.8),N)]:
    tr=curve(k,init=v0,T=8,lim=4.9)
    b.plot(*tr.y,color=col,lw=1.85);b.plot(*v0,'o',ms=4.5,c=col)
b.plot(0,0,'o',c=G,ms=4)
b.set(xlabel=r'位置 $q$',ylabel=r'速度 $v$',xlim=(-2.1,2.1),ylim=(-2.9,2.9));save('local')
# 05. diagram and true traces
s=np.loadtxt(code/'CartPendulumSOS/traces.csv',skiprows=1,delimiter=',')
if not np.isclose(np.degrees(s[0,3]), 20.0):
    raise ValueError("Restore the book data with python experiments/CartPendulumSOS/run.py --angle 20")
fig,ax=plt.subplots(figsize=(7.4,2.67))
for off,tm in zip([0,1.65,3.3],[0.,.67,4.]):
    row=s[int(round(tm*300))]
    pos=off+row[1];theta=row[3]; bob=(pos+.65*np.sin(theta),.22+.65*np.cos(theta))
    ax.plot([off-.5,off+1.1],[0,0],lw=2.,color='#96ACB7')
    ax.plot([off,off],[-.035,.04],lw=2,c=O)
    ax.add_patch(Rectangle((pos-.2,.075),.4,.145,fc=N,ec=N))
    for dx in [-.129,.129]:
        ax.add_patch(Circle((pos+dx,.056),.053,fc='#7192a0',ec=N,lw=.6))
    ax.plot([pos,pos],[.22,.92],'--',lw=.85,c='#7ca5ad')
    ax.plot([pos,bob[0]],[.22,bob[1]],lw=3,c=G)
    ax.add_patch(Circle(bob,.067,fc=O,zorder=5))
    ax.add_patch(Circle((pos,.22),.028,fc='white',ec=N,zorder=5))
    if tm==0:
        ax.annotate('',xy=(pos+.61,.155),xytext=(pos+.22,.155),arrowprops=dict(arrowstyle='-|>',color=G,lw=1.5))
        ax.text(pos+.47,.21,'$F$',ha='center',color=G)
        ax.add_patch(Arc((pos,.22),.68,.68,theta1=70,theta2=90,color=O,lw=.95))
        ax.text(pos+.075,.64,r'$\theta$',ha='center',va='center',fontsize=11.5,color=N)
    ax.text(off+.28,-.14,rf'$t={tm:.2f}$ s',ha='center',color=N)
ax.set(xlim=(-.53,4.43),ylim=(-.22,1.02),aspect='equal');ax.axis('off');save('cart')
a,b=pair(2.68)
for ax,col,labname,factor in [(a,3,'摆角 (°)',180/np.pi),(b,1,'位移 (m)',1.)]:
    ax.plot(s[:,0],s[:,col]*factor,c=G,lw=2.5,label='真实三角函数')
    ax.plot(s[::75,0],s[::75,col+7]*factor,'o',ms=3.7,mec=O,mfc='white',label='泰勒近似')
    ax.set(xlabel='时间 (s)',ylabel=labname,xlim=(0,8),xticks=range(0,9,2))
a.legend(loc='upper right');save('cart-traces')
a,b=pair(2.62)
a.plot(s[:,0],s[:,-1]*1000,c=O)
a.set(xlabel='时间 (s)',ylabel='摆角差 (千分之一度)',xlim=(0,8),xticks=range(0,9,2))
b.semilogy(s[:,0],s[:,6],color=G,label=r'$V(t)$')
b.semilogy(s[:,0],s[0,6]*np.exp(-.9952*s[:,0]),'--',color=O,label='余项估计上界')
b.set(xlabel='时间 (s)',ylabel='函数值',xlim=(0,8),xticks=range(0,9,2));b.legend()
save('cart-err')
fig,ax=plt.subplots(figsize=(7.2,1.82))
ax.plot(s[:,0],s[:,5],c=B)
ax.set(xlabel='时间 (s)',ylabel='控制力 (N)',xlim=(0,8),xticks=range(9))
ax.scatter([0],[s[0,5]],color=O,clip_on=False,zorder=4)
ax.text(.22,10.6,'13.63 N',c=O,size=10)
save('force')
