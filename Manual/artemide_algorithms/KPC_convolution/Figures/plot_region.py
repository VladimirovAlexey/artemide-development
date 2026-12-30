# Figure region.pdf: integration region of KPC_DYconv in different variables (left),
# and the integration nodes of mode 2 (right)
# run from this folder: python3 plot_region.py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Q,qT,M=10.,3.,1.                       # GeV
NU,NNU=20,11                           # number of nodes in u and nu
tau=np.hypot(Q,qT); c=np.sqrt(M*(M+qT)); vm=np.arcsinh(Q/c)
P=lambda u:c*np.sinh(vm*np.sin(u))

# (p,nu) -> variables of the plots
def kk(p,nu):
    r=np.hypot(p,qT)
    return (r+qT*np.cos(nu))/2,(r-qT*np.cos(nu))/2
def xi(p,nu):                          # xi_{1,2}/x_{1,2}
    S=qT*np.hypot(p,qT)*np.cos(nu)/tau**2
    L=np.sqrt(np.maximum(Q**2-p**2,0)*(Q**2+(qT*np.sin(nu))**2))/tau**2
    return (1+S+L)/2,(1-S+L)/2
def delta(p,nu): return np.hypot(p,qT)*np.cos(nu),p*np.sin(nu)

pi=np.pi
# name: (p,nu),marker,size
points={1:((Q,0),'>',6),2:((Q,pi),'<',6),3:((0,0),'o',6),4:((0,pi),'s',5.5),5:((0,pi/2),'D',5),6:((Q,pi/2),'*',9)}
# variables, labels, limits, offsets of point names (in points)
rows=[
 (kk,r'$|\mathbf{k}_1|$ [GeV]',r'$|\mathbf{k}_2|$ [GeV]',(-.6,8),(-.6,8),
  {1:(7,-3),2:(-3,8),3:(5,-10),4:(-15,3),5:(-13,-9),6:(6,5)}),
 (xi,r'$\xi_1/x_1$',r'$\xi_2/x_2$',(.28,1.1),(.28,1.1),
  {1:(1,-12),2:(-14,-7),3:(7,-4),4:(-6,8),5:(6,5),6:(-14,-9)}),
 (delta,r'$\Delta_{\parallel}$ [GeV]',r'$\Delta_{\perp}$ [GeV]',(-13,13),(-13,13),
  {1:(6,4),2:(-16,4),3:(1,-14),4:(-9,-14),5:(-4,-14),6:(-5,8)}),
]

plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
fig,ax=plt.subplots(3,2,figsize=(7.0,9.9))
u=(np.polynomial.legendre.leggauss(NU)[0]+1)*pi/4
nu=pi*(np.arange(NNU)+.5)/NNU
U,N=np.meshgrid(u,nu)
pp=Q*np.sin(np.linspace(0,pi/2,300))

for (f,lx,ly,xl,yl,off),(aL,aR) in zip(rows,ax):
    end=2*pi if f is delta else pi     # (nu,2pi-nu) are the same point in the first two planes
    t=np.linspace(0,end,400)
    for p in np.arange(1,Q): aL.plot(*f(p,t),color='tab:blue',lw=.7)
    for n in np.arange(0,end+1e-6,pi/12): aL.plot(*f(pp,n),color='tab:orange',lw=.7)
    aR.plot(*f(P(U),N),'.',color='tab:blue',ms=3)
    for a in (aL,aR):
        if f is delta:
            a.plot(*f(Q,t),'k',lw=1.2)
            a.plot(*f(0,t[t<=pi]),'k--',lw=1.2)
        else:
            for e in (0,Q): a.plot(*f(e,t),'k--' if e==0 else 'k',lw=1.2)
            for n in (0,pi): a.plot(*f(pp,n),'k',lw=1.2)
        for i,((p,n),m,s) in points.items():
            x,y=f(p,n)
            a.plot(x,y,m,color='tab:red',mec='w',mew=.5,ms=s,zorder=5,clip_on=False)
            if f is delta and i==6: a.plot(x,-y,m,color='tab:red',mec='w',mew=.5,ms=s,zorder=5)
            a.annotate(r'$a_%d$'%i,(x,y),off[i],textcoords='offset points',color='tab:red',fontsize=11,zorder=6,
                bbox=dict(fc='w',ec='none',pad=.4,alpha=.8))
        a.set(xlabel=lx,ylabel=ly,xlim=xl,ylim=yl); a.set_aspect('equal')
fig.tight_layout(); fig.savefig('region.pdf')

if __name__=='__main__':               # independent check of formulas used in the plot
    rng=np.random.default_rng(0); p=rng.uniform(0,Q,1000); n=rng.uniform(0,2*pi,1000)
    (k1,k2),(z1,z2),(d1,d2)=kk(p,n),xi(p,n),delta(p,n)
    for a,b in ((k1,np.hypot(qT+d1,d2)/2),(k2,np.hypot(qT-d1,d2)/2),(k1**2,tau**2*z1*(1-z2)),(k2**2,tau**2*z2*(1-z1))):
        assert np.allclose(a,b,atol=1e-10)
    assert (k1+k2<tau).all() and (abs(k1-k2)<qT).all() and (k1+k2>qT).all()
    for i,((p,n),m,s) in points.items(): print(i,kk(p,n),xi(p,n),delta(p,n))
