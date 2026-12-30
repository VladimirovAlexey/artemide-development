# Figure LPlimit.pdf: ratio of the KPC convolution integrals to their LP limits versus Q
# run from this folder: python3 plot_LPlimit.py  (the table is in LPlimit.dat)
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

data=np.loadtxt('LPlimit.dat')
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
fig,ax=plt.subplots(2,2,figsize=(7.0,5.6),sharex=True)
for col,(n,title) in enumerate([(2,r'Drell-Yan, $\Sigma_U$'),(5,r'SIDIS, $F_{UU,T}$')]):
    for qT,color in ((.5,'tab:blue'),(1.,'tab:orange'),(2.,'tab:green')):
        d=data[(data[:,1]==qT)&(data[:,0]>2.5*qT)]; d=d[np.unique(d[:,0],return_index=True)[1]]
        Q,R,R2=d[:,0],d[:,n]/d[:,n+2],d[:,n+1]/d[:,n+2]
        for a,y,y2 in ((ax[0,col],R,R2),(ax[1,col],abs(R-1),abs(R2-1))):
            a.plot(Q,y,color=color,lw=1.4,label=r'$|\mathbf{q}_T|=%g$ GeV'%qT); a.plot(Q[::3],y2[::3],'o',color=color,ms=3.5)
        s=Q>20; print(title,qT,'power at Q>20:',np.polyfit(np.log(Q[s]),np.log(abs(R[s]-1)),1)[0].round(2),'R(10,30,90,190)=',np.interp([10,30,91,190],Q,R).round(4))
    q=np.array([12.,190.]); ax[1,col].plot(q,(.25 if col==0 else .1)*(q/12)**-2.,'k:',lw=1.2); ax[1,col].text(60,.02 if col==0 else .008,r'$\sim Q^{-2}$')
    ax[0,col].axhline(1,color='k',lw=.8,ls='--'); ax[0,col].set(title=title,ylim=(.9,3.) if col==0 else (.95,1.7))
    ax[1,col].set(xscale='log',yscale='log',xlabel=r'$Q$ [GeV]',ylim=(5e-4,3),xlim=(1.4,200))
    ax[1,col].set_xticks([2,5,10,20,50,100,200],['2','5','10','20','50','100','200']); ax[1,col].minorticks_off()
ax[0,0].set_ylabel(r'$I/I_{\mathrm{LP}}$'); ax[1,0].set_ylabel(r'$|I/I_{\mathrm{LP}}-1|$'); ax[0,1].legend(frameon=False)
fig.tight_layout(); fig.savefig('LPlimit.pdf')
