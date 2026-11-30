import numpy as np,pandas as pd,matplotlib.pyplot as plt
from pathlib import Path
out=Path(__file__).parent
rng=np.random.default_rng(20261201); N=5000; rows=[]; diag=[]; epochs=[]
for s in range(24):
 x=np.sort(np.r_[rng.uniform(0,.22,30),rng.uniform(.43,.58,25),rng.uniform(.82,1,45)])
 X=[np.c_[np.ones(100),x],np.c_[np.ones(100),x,x*x],np.c_[np.ones(100),x,np.sin(2*np.pi*x),np.cos(2*np.pi*x)],np.c_[np.ones(100),x,x*x,np.sin(2*np.pi*x),np.cos(2*np.pi*x)]]
 for modern in [.007,.0005]:
  sig=np.where(x<.3,.035,np.where(x<.7,.020,modern)); H=np.maximum(0,x[:,None]-x[15:85])/sig[:,None]; h=np.maximum(0,x-.5)/sig
  epochs.extend((s,modern,i,t,e) for i,(t,e) in enumerate(zip(x,sig)))
  for j,a in enumerate(X):
   q=np.linalg.qr(a/sig[:,None])[0]; R=H-q@(q.T@H); U=R/np.linalg.norm(R,axis=0); r=h-q@(q.T@h); eta=r@r/(h@h)
   diag.append((s,modern,j,eta,r@r)); cal=np.max((U.T@rng.standard_normal((100,N)))**2,axis=0); th=np.quantile(cal,.95)
   noise=U.T@rng.standard_normal((100,N)); b=.1*x+.12*x*x+.02*np.sin(2*np.pi*x)
   for d in ([0,.1,.2,.36525,.4,.8,1.6,3.2] if j==3 else [0]):
    v=np.max((noise+(U.T@((b+d*np.maximum(0,x-.5))/sig))[:,None])**2,axis=0); k=np.count_nonzero(v>th);p=k/N;z=1.96;den=1+z*z/N;c=(p+z*z/(2*N))/den; w=z*np.sqrt(p*(1-p)/N+z*z/(4*N*N))/den;rows.append((s,modern,j,d,th,k,p,c-w,c+w))
   
pd.DataFrame(rows,columns='schedule modern model hinge threshold count rate wilson_low wilson_high'.split()).to_csv(out/'results.csv',index=False)
pd.DataFrame(diag,columns='schedule modern model eta information'.split()).to_csv(out/'diagnostic.csv',index=False)
pd.DataFrame(epochs,columns='schedule modern index x sigma'.split()).to_csv(out/'epochs.csv',index=False)
a=pd.read_csv(out/'results.csv');b=pd.read_csv(out/'diagnostic.csv')
for name,data,xcol,ycol in [('power',a[a.model==3],'hinge','rate'),('false_positive',a[a.hinge==0],'model','rate'),('identifiability',b,'model','eta')]:
 fig,ax=plt.subplots(figsize=(7,3.5))
 for m,g in data.groupby('modern'):
  t=g.groupby(xcol)[ycol].agg(['mean','min','max']); xx=t.index.to_numpy(); yy=t['mean'].to_numpy();ax.plot(xx,yy,'o-',label=f'Modern σ = {m} d');ax.fill_between(xx,t['min'].to_numpy(),t['max'].to_numpy(),alpha=.17)
 if xcol=='model':ax.set_xticks(range(4),['Linear','Quadratic','Periodic','Combined'])
 ax.set(xlabel='Injected hinge (days)' if xcol=='hinge' else 'Background model',ylabel='Independent hinge fraction' if ycol=='eta' else 'Rejection probability');ax.legend();fig.tight_layout();fig.savefig(out/(name+'.png'),dpi=180);plt.close(fig)
print(a.groupby(['modern','model','hinge']).rate.agg(['mean','min','max']).to_string());print(b.groupby(['modern','model']).eta.agg(['mean','min','max']).to_string())
