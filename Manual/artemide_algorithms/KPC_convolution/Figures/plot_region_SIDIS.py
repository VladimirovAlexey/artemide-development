# Figure region_SIDIS.pdf: integration region of KPC_SIDISconv in different variables (left),
# and the integration nodes of mode 2 (right)
# run from this folder: python3 plot_region_SIDIS.py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Q,qT,x1,M=10.,3.,.6,1.                 # GeV
NV,NNU=20,11                           # number of nodes in v and nu
tau=np.sqrt(Q**2-qT**2); c=np.sqrt(M*(M+qT)); h=2/x1-1; pi=np.pi
def pmax(nu): return np.sqrt((h*qT*np.cos(nu)+np.sqrt((h**2-1)*(tau**2+(qT*np.cos(nu))**2)))**2-qT**2)

# (p,nu) -> variables of the plots
def kk(p,nu):
    r=np.hypot(p,qT)
    return (r+qT*np.cos(nu))/2,(r-qT*np.cos(nu))/2
def xz(p,nu):                          # xi/x1, zeta/z1
    S=qT*np.hypot(p,qT)*np.cos(nu)/tau**2
    L=np.sqrt((Q**2+p**2)*(Q**2-(qT*np.sin(nu))**2))/tau**2
    return (1-S+L)/2,2/(1+S+L)
def delta(p,nu): return -np.hypot(p,qT)*np.cos(nu),p*np.sin(nu)

# name: nu, at the boundary (True) or at p=0 (False), marker, size
points={1:(0,True,'>',6),2:(pi,True,'<',6),3:(0,False,'o',6),4:(pi,False,'s',5.5),5:(pi/2,False,'D',5),6:(pi/2,True,'*',9)}
rows=[
 (kk,r'$|\mathbf{k}_1|$ [GeV]',r'$|\mathbf{k}_2|$ [GeV]',(-1,17),(-1,17),
  {1:(-4,-14),2:(-4,8),3:(4,-10),4:(-15,3),5:(-13,-9),6:(6,3)}),
 (xz,r'$\xi/x_1$',r'$\zeta/z_1$',(.93,1.8),(.32,1.05),
  {1:(7,-4),2:(7,-3),3:(7,-3),4:(2,7),5:(6,-7),6:(7,-4)}),
 (delta,r'$\Delta_{\parallel}$ [GeV]',r'$\Delta_{\perp}$ [GeV]',(-35,21),(-28,28),
  {1:(-16,-3),2:(6,-3),3:(-9,-14),4:(1,-14),5:(-4,-14),6:(4,6)}),
]

plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
fig,ax=plt.subplots(3,2,figsize=(7.0,9.9))
w=(np.polynomial.legendre.leggauss(NV)[0]+1)/2
nu=pi*(np.arange(NNU)+.5)/NNU
W,N=np.meshgrid(w,nu)
PN=c*np.sinh(W*np.arcsinh(pmax(N)/c))
s=np.linspace(0,1,300)**1.5

for (f,lx,ly,xl,yl,off),(aL,aR) in zip(rows,ax):
    end=2*pi if f is delta else pi     # (nu,2pi-nu) are the same point in the first two planes
    t=np.linspace(0,end,1200)
    for p in np.arange(2,pmax(0),2):
        inside=np.where(p<pmax(t),1,np.nan); X,Y=f(p,t)
        aL.plot(X*inside,Y,color='tab:blue',lw=.7)
    for n in np.arange(0,end+1e-6,pi/12): aL.plot(*f(s*pmax(n),n),color='tab:orange',lw=.7)
    aR.plot(*f(PN,N),'.',color='tab:blue',ms=3)
    for a in (aL,aR):
        a.plot(*f(pmax(t),t),'k',lw=1.2)
        a.plot(*f(0*t[t<=pi],t[t<=pi]),'k--',lw=1.2)
        if f is not delta:
            for n in (0,pi): a.plot(*f(s*pmax(n),n),'k',lw=1.2)
        for i,(n,b,m,sz) in points.items():
            x,y=f(pmax(n) if b else 0.,n)
            a.plot(x,y,m,color='tab:red',mec='w',mew=.5,ms=sz,zorder=5,clip_on=False)
            if f is delta and i==6: a.plot(x,-y,m,color='tab:red',mec='w',mew=.5,ms=sz,zorder=5)
            a.annotate(r'$b_%d$'%i,(x,y),off[i],textcoords='offset points',color='tab:red',fontsize=11,zorder=6,
                bbox=dict(fc='w',ec='none',pad=.4,alpha=.8))
        a.set(xlabel=lx,ylabel=ly,xlim=xl,ylim=yl); a.set_aspect('equal' if f is not xz else (xl[1]-xl[0])/(yl[1]-yl[0]))
fig.tight_layout(); fig.savefig('region_SIDIS.pdf')

if __name__=='__main__':               # independent check of formulas used in the plot
    rng=np.random.default_rng(0); n=rng.uniform(0,2*pi,1000); p=rng.uniform(0,1,1000)*pmax(n)
    (k1,k2),(X,Z),(d1,d2)=kk(p,n),xz(p,n),delta(p,n)
    for a,b in ((k1,np.hypot(d1-qT,d2)/2),(k2,np.hypot(d1+qT,d2)/2),(k1**2,tau**2*X*(1/Z-1)),(k2**2,tau**2/Z*(X-1))):
        assert np.allclose(a,b,atol=1e-9)
    assert (x1*X<1).all() and (abs(k1-k2)<qT).all() and (k1+k2>qT).all()
    d1,d2=delta(pmax(n),n)             # the boundary is the circle
    assert np.allclose(np.hypot(d1+h*qT,d2),np.sqrt(h**2-1)*Q) and np.allclose(xz(pmax(n),n)[0],1/x1)
    r=np.sqrt(1-x1); g=qT/Q            # table of special points
    T={1:((r+g)/x1*Q,r*(1+r*g)/x1*Q,1/x1,1/(1+Q**2*(r+g)**2/x1/tau**2)),2:((r-g)/x1*Q,r*(1-r*g)/x1*Q,1/x1,1/(1+Q**2*(r-g)**2/x1/tau**2)),
       3:(qT,0,1,tau**2/Q**2),4:(0,qT,Q**2/tau**2,1),5:(qT/2,qT/2,(1+Q/tau)/2,2/(1+Q/tau)),6:(tau*r/x1,tau*r/x1,1/x1,x1)}
    for i,(n,b,m,sz) in points.items():
        p=pmax(n) if b else 0.
        assert np.allclose(kk(p,n)+xz(p,n),T[i],atol=1e-9),i
        print(i,kk(p,n),xz(p,n),delta(p,n))
