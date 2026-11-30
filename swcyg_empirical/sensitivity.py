# separate script, imports model definitions without rerunning simulations
from analyze import *
a=pd.read_csv(OUT/'historical_clean.csv'); s=pd.read_csv(OUT/'tess_sectors.csv');lo,hi=a.cycle.min(),a.cycle.max();span=hi-lo;periods=np.geomspace(15,150,48);taus=np.linspace(.15,.85,36)
x=(a.cycle.values-lo)/span;y=a.oc.values; sig=a.sigma.values;xp=(s.cycle.values-lo)/span;w=y/sig
rows=[]
def design(x,p,t,width):
 ang=2*np.pi*x*span*P/(365.25*p);z=x-t;h=np.maximum(z,0) if width==0 else width*np.logaddexp(0,z/width);return np.column_stack([np.ones(len(x)),x,x*x,np.sin(ang),np.cos(ang),h])
for years in [0,.5,1,2,5,10,15]:
 width=years*365.25/(span*P);best=(np.inf,None)
 for p in periods:
  for t in taus:
   D=design(x,p,t,width); beta=np.linalg.lstsq(D/sig[:,None],w,rcond=None)[0];chi=np.sum((w-D@beta/sig)**2)
   if chi<best[0]:best=(chi,(p,t,beta))
 chi,(p,t,beta)=best;pred=design(xp,p,t,width)@beta;rows.append(dict(width_years=years,chi=chi,period=p,tau=t,rmse=np.sqrt(np.mean((pred-s.oc)**2))))
pd.DataFrame(rows).to_csv(OUT/'smooth_transition.csv',index=False); print(pd.DataFrame(rows).to_string(index=False))
# additional flexible smooth two-harmonic model; no claim of physical fit
harm=[]
for n in [1,2,3]:
 best=(np.inf,None)
 for p in periods:
  def D(x):
   ang=2*np.pi*x*span*P/(365.25*p);return np.column_stack([np.ones(len(x)),x,x*x]+[fn(j*ang) for j in range(1,n+1) for fn in [np.sin,np.cos]])
  A=D(x);beta=np.linalg.lstsq(A/sig[:,None],w,rcond=None)[0];chi=np.sum((w-A@beta/sig)**2)
  if chi<best[0]:best=(chi,(p,beta,np.sqrt(np.mean((D(xp)@beta-s.oc)**2))))
 harm.append(dict(harmonics=n,chi=best[0],period=best[1][0],rmse=best[1][2],bic=best[0]+(4+2*n)*np.log(len(x))))
 print('harmonics',n,best[0],best[1][0],best[1][2]);
pd.DataFrame(harm).to_csv(OUT/'harmonics.csv',index=False)
