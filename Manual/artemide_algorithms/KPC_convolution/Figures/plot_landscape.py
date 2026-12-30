# Figure landscape.pdf: the integrand of KPC_DYconv in different variables
# run from this folder: python3 plot_landscape.py  (the table of f1*f2 is in landscape.dat)
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

M=1.; NU,NN=200,96                     # NU,NN = size of the table
POS,NEG=np.array([.62,.78,.93]),np.array([.96,.74,.58])   # colors of positive and negative parts
# Q, qT, title, lower limit in z, upper limit in |k1|,|k2|, step of grid in p (for |k|-plot, for p-plot)
cases=[(91.1876,10.,r'$Q=M_Z$, $|\mathbf{q}_T|=10$ GeV, $\sqrt{s}=13$ TeV',-.1,13.,2.,5.),
       (12.,1.2,r'$Q=12$ GeV, $|\mathbf{q}_T|=1.2$ GeV, $\sqrt{s}=38.8$ GeV',-.6,6.7,1.,1.)]
data=np.loadtxt('landscape.dat')
u0,nu0=np.pi/2*(np.arange(NU)+.5)/NU,np.pi*(np.arange(NN)+.5)/NN

def interpolate(F,u,nu):               # linear interpolation of the table
    G=np.array([np.interp(u,u0,f) for f in F.T])
    return np.array([np.interp(nu,nu0,g) for g in G.T])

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
fig=plt.figure(figsize=(7.2,8.6))
for n,(Q,qT,title,z0,kmax,dk,dp) in enumerate(cases):
    F=data[:,n].reshape(NU,NN)
    c=np.sqrt(M*(M+qT)); vm=np.arcsinh(Q/c)
    nu1=np.linspace(0,np.pi,289)
    pmax=np.sqrt((2*kmax-qT)**2-qT**2)
    for i in range(3):
        # the points are equidistant in the plotted variable (for the first plot, denser at small p)
        if i==0: p1=min(pmax,Q*.99999)*np.linspace(0,1,400)**1.5
        elif i==1: p1=np.linspace(0,Q*.99999,400)
        else: p1=c*np.sinh(vm*np.sin(np.linspace(0,np.pi/2*.9999,400)))
        u1=np.arcsin(np.minimum(np.arcsinh(p1/c)/vm,1))
        u,nu=np.meshgrid(u1,nu1,indexing='ij'); p=np.meshgrid(p1,nu1,indexing='ij')[0]
        f=interpolate(F,u1,nu1)
        r=np.hypot(p,qT); qs=(qT*np.sin(nu))**2; root=np.sqrt((Q**2-p**2)*(Q**2+qs))
        if i==0:                       # d^2k1 d^2k2 delta(qT-k1-k2)
            x,y,z=(r+qT*np.cos(nu))/2,(r-qT*np.cos(nu))/2,f/root
            lx,ly,X,Y=r'$|\mathbf{k}_1|$ [GeV]',r'$|\mathbf{k}_2|$ [GeV]',(0,kmax),(0,kmax)
            line=lambda s:near(p,dk,.014*kmax/s)
        elif i==1:                     # dp dnu
            x,y,z=p,nu,f*(p**2+qs)/r/root
            lx,ly,X,Y=r'$p$ [GeV]',r'$\nu$',(0,Q),(0,np.pi)
            line=lambda s:near(p,dp,.007*Q/s)
        else:                          # du dnu
            x,y,z=u,nu,f*(p**2+qs)/r/root*vm*np.cos(u)*np.sqrt(p**2+c**2)
            lx,ly,X,Y=r'$u$',r'$\nu$',(0,np.pi/2),(0,np.pi)
            line=lambda s:near(u,np.pi/40,.007*np.pi/2/s)
        z=np.clip(z/z.max(),z0,1)
        b,(s1,s2)=shaded(x,y,z,(X,Y,(z0,1))); b=b[...,None]
        grid=line(s1)|near(nu,np.pi/12,.022/s2)
        col=np.where(z[...,None]>=0,POS,NEG)*b
        col=np.where(grid[...,None],col*.5,col)
        a=fig.add_subplot(3,2,2*i+n+1,projection='3d')
        a.plot_surface(x,y,z,facecolors=np.clip(col,0,1),rcount=400,ccount=289,linewidth=0,antialiased=False,shade=False,rasterized=True)
        a.set(xlim=X,ylim=Y,zlim=(z0,1))
        a.set_xlabel(lx,labelpad=-3); a.set_ylabel(ly,labelpad=-3)
        a.tick_params(pad=-2,labelsize=8); a.set_zticks([0,.5,1] if z0>-.5 else [-.5,0,.5,1])
        if i==0: a.set_title(title,fontsize=10,pad=4); a.view_init(38,-25)
        else:
            a.set_yticks([0,np.pi/2,np.pi],['0',r'$\pi/2$',r'$\pi$']); a.view_init(35,-50)
            if i==2: a.set_xticks([0,np.pi/4,np.pi/2],['0',r'$\pi/4$',r'$\pi/2$'])
fig.subplots_adjust(left=.02,right=.95,bottom=.04,top=.96,hspace=.12,wspace=.08)
fig.savefig('landscape.pdf',dpi=400)
