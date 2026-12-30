# Figure landscape_SIDIS.pdf: the integrand of KPC_SIDISconv in different variables
# run from this folder: python3 plot_landscape_SIDIS.py  (the table of K*f1*D1 is in landscape_SIDIS.dat)
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

M=1.; NU,NN=240,96                     # NU,NN = size of the table
POS,NEG=np.array([.62,.78,.93]),np.array([.96,.74,.58])   # colors of positive and negative parts
# Q, qT, x, title, lower limit in z, upper limit in |k1|,|k2|, step of grid in p (for |k|-plot, for p-plot)
cases=[(1.5,.3,.1,'$Q=1.5$ GeV, $|\\mathbf{q}_T|=0.3$ GeV\n$x=0.1$, $\\sqrt{s}=7.26$ GeV',-.1,2.,.25,2.),
       (3.,.6,.1,'$Q=3$ GeV, $|\\mathbf{q}_T|=0.6$ GeV\n$x=0.1$, $\\sqrt{s}=17.3$ GeV',-.1,3.,.5,5.),
       (10.,2.,.02,'$Q=10$ GeV, $|\\mathbf{q}_T|=2$ GeV\n$x=0.02$, $\\sqrt{s}=140$ GeV',-.1,5.,.5,100.)]
data=np.loadtxt('landscape_SIDIS.dat')
u0,nu0=(np.arange(NU)+.5)/NU,np.pi*(np.arange(NN)+.5)/NN   # u=v/vm

def shaded(x,y,z,lim):                 # brightness from the angle between the normal and the light,
                                       # and stretching of the surface along two coordinates (for the width of lines)
    X,Y,Z=[(a-l[0])/(l[1]-l[0])*s for a,l,s in zip((x,y,z),lim,(1,1,.75))]
    t1,t2=[np.stack([np.gradient(a,axis=i) for a in (X,Y,Z)],-1) for i in (0,1)]
    st=[np.linalg.norm(t,axis=-1)/(np.linalg.norm(t[...,:2],axis=-1)+1e-300) for t in (t1,t2)]
    n=np.cross(t1,t2); n/=np.linalg.norm(n,axis=-1,keepdims=True)+1e-300
    n*=np.sign(n[...,2:]+1e-300)
    light=np.array([.35,-.75,.6]); light/=np.linalg.norm(light)
    return .5+.55*np.clip(n@light,0,1),st

def near(x,step,width): return abs(x-step*np.round(x/step))<width/2

plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9})
fig=plt.figure(figsize=(10.2,8.8))
for n,(Q,qT,x,title,z0,kmax,dk,dp) in enumerate(cases):
    F=data[:,n].reshape(NU,NN)
    t2=Q**2-qT**2; x1=x*t2/Q**2; h=2/x1-1; c=np.sqrt(M*(M+qT))
    nu1=np.linspace(0,np.pi,289); cn=np.cos(nu1)
    pm=np.sqrt((h*qT*cn+np.sqrt((h**2-1)*(t2+(qT*cn)**2)))**2-qT**2); vm=np.arcsinh(pm/c)
    for i in range(3):
        # the points are equidistant in the plotted variable (for the first two plots, denser at small p)
        s1=np.linspace(0,1,500)[:,None]
        if i==0: p=np.minimum(np.sqrt((2*kmax-qT)**2-qT**2),pm)*s1**1.5
        elif i==1: p=pm*s1**2.5
        else: p=c*np.sinh(vm*s1)
        v=np.arcsinh(p/c); u=np.minimum(v/vm,1); nu=np.broadcast_to(nu1,p.shape)
        G=np.array([np.interp(nu1,nu0,f) for f in F])
        f=np.array([np.interp(u[:,j],np.append(u0,1),np.append(G[:,j],0)) for j in range(len(nu1))]).T   # F=0 at the boundary
        r=np.hypot(p,qT); qs=(qT*np.sin(nu))**2; root=np.sqrt((Q**2+p**2)*(Q**2-qs))
        f=f/(1+(qT*r*cn+root)/t2)      # zeta/(2z)
        if i==0:                       # d^2k1 d^2k2 delta(qT+k1-k2)
            x_,y,z=(r+qT*cn)/2,(r-qT*cn)/2,f/root
            lx,ly,X,Y=r'$|\mathbf{k}_1|$ [GeV]',r'$|\mathbf{k}_2|$ [GeV]',(0,kmax),(0,kmax)
            line=lambda s:near(p,dk,.014*kmax/s)
        elif i==1:                     # dp dnu
            x_,y,z=p,nu,f*(p**2+qs)/r/root
            lx,ly,X,Y=r'$p$ [GeV]',r'$\nu$',(0,pm.max()),(0,np.pi)
            line=lambda s:near(p,dp,.007*pm.max()/s)
        else:                          # dv dnu
            x_,y,z=v,nu,f*(p**2+qs)/r/root*np.sqrt(p**2+c**2)
            lx,ly,X,Y=r'$v$',r'$\nu$',(0,vm.max()),(0,np.pi)
            line=lambda s:near(v,.25,.007*vm.max()/s)
        if i:                          # width of the peak after the integration over nu
            e=np.linspace(0,x_.max(),20001); w=sum(np.interp(e,x_[:,j],z[:,j],right=0) for j in range(len(nu1)))
            print(title.replace('\n',' '),lx,'max %.2f'%x_.max(),'position %.2f'%e[w.argmax()],'width/range %.4f'%((w>w.max()/2).mean()))
        z=np.clip(z/z.max(),z0,1)
        b,(s1_,s2)=shaded(x_,y,z,(X,Y,(z0,1))); b=b[...,None]
        grid=line(s1_)|near(nu,np.pi/12,.022/s2)
        col=np.where(z[...,None]>=0,POS,NEG)*b
        col=np.where(grid[...,None],col*.5,col)
        a=fig.add_subplot(3,3,3*i+n+1,projection='3d')
        a.plot_surface(x_,y,z,facecolors=np.clip(col,0,1),rcount=500,ccount=289,linewidth=0,antialiased=False,shade=False,rasterized=True)
        a.set(xlim=X,ylim=Y,zlim=(z0,1))
        a.set_xlabel(lx,labelpad=-3); a.set_ylabel(ly,labelpad=-3)
        a.tick_params(pad=-2,labelsize=8); a.set_zticks([0,.5,1] if z0>-.5 else [-.5,0,.5,1])
        a.xaxis.set_major_locator(plt.MaxNLocator(4))
        if i==0: a.yaxis.set_major_locator(plt.MaxNLocator(4))
        if i==0: a.set_title(title,fontsize=10,pad=4); a.view_init(38,-25)
        else: a.set_yticks([0,np.pi/2,np.pi],['0',r'$\pi/2$',r'$\pi$']); a.view_init(35,-50)
fig.subplots_adjust(left=.01,right=.96,bottom=.04,top=.94,hspace=.12,wspace=.08)
fig.savefig('landscape_SIDIS.pdf',dpi=300)
