from analyze import *
rng=np.random.default_rng(20261130)
a=pd.read_csv(OUT/'historical_clean.csv'); d=pd.read_csv(OUT/'tess_minima.csv'); d=d[d.accepted]; m=d[d.kind=='primary']; s=m.groupby('sector').agg(cycle=('cycle','mean'),oc=('oc','mean'),n=('oc','size'),sd=('oc','std')).reset_index();s['sigma']=np.maximum(.002,s.sd.fillna(0)/np.sqrt(s.n));s.to_csv(OUT/'tess_sectors.csv',index=False)
pairs=m.merge(d[d.kind=='secondary'].assign(cycle=lambda v:v.cycle-.5),on=['sector','cycle'],suffixes=('_p','_s'));pairs['difference']=pairs.oc_s-pairs.oc_p;pairs[['sector','cycle','difference']].to_csv(OUT/'paired.csv',index=False)
lo,hi=a.cycle.min(),a.cycle.max();span=hi-lo; periods=np.geomspace(15,150,48); taus=np.linspace(.15,.85,36); names=['L','Q','P','QP']
def X(x,name,p=None,offset=None):
 c=[np.ones(len(x)),x];
 if 'Q' in name:c.append(x*x)
 if 'P' in name:
  ang=2*np.pi*x*span*P/(365.25*p);c.extend([np.sin(ang),np.cos(ang)])
 if offset is not None:c.append(offset)
 return np.column_stack(c)
class Scan:
 def __init__(self,x,sig,name,offset=None):
  self.x=x;self.sig=sig;self.name=name;self.p=periods if 'P' in name else [np.nan];self.q=[];self.u=[];self.info=[];self.rel=[];self.design=[]
  h=np.maximum(x[:,None]-taus,0)/sig[:,None];ql=np.linalg.qr(X(x,'L',offset=offset)/sig[:,None])[0];den=np.sum((h-ql@(ql.T@h))**2,axis=0)
  for p in self.p:
   xx=X(x,name,p,offset);q=np.linalg.qr(xx/sig[:,None])[0];hh=h-q@(q.T@h);info=np.sum(hh**2,axis=0);self.q.append(q);self.u.append(hh/np.sqrt(info));self.info.append(info);self.rel.append(info/den);self.design.append(xx)
  self.qa=np.concatenate(self.q,axis=1);self.ua=np.concatenate(self.u,axis=1);self.k=self.q[0].shape[1]
 def stats(self,y):
  e=np.sum((self.qa.T@y).reshape(len(self.p),self.k,-1)**2,axis=1);h=(self.ua.T@y).reshape(len(self.p),len(taus),-1)**2;return np.maximum((e[:,None,:]+h).reshape(len(self.p)*len(taus),-1).max(axis=0)-e.max(axis=0),0)
 def fit(self,y,br=False):
  w=y/self.sig;e=np.sum((self.qa.T@w).reshape(len(self.p),self.k)**2,axis=1);h=(self.ua.T@w).reshape(len(self.p),len(taus))**2
  if br:i,j=np.unravel_index(np.argmax(e[:,None]+h),h.shape)
  else:i=int(np.argmax(e));j=None
  xx=self.design[i];
  if br:xx=np.column_stack([xx,np.maximum(self.x-taus[j],0)])
  beta=np.linalg.lstsq(xx/self.sig[:,None],w,rcond=None)[0];mu=xx@beta;return dict(i=i,j=j,period=None if not np.isfinite(self.p[i]) else self.p[i],tau=None if j is None else taus[j],beta=beta,mu=mu,chi=np.sum(((y-mu)/self.sig)**2))
 def sim(self,mu,delta=0,B=5000):
  w=(mu+delta*np.maximum(self.x-.5,0))/self.sig;return np.concatenate([self.stats(w[:,None]+rng.normal(size=(len(w),min(250,B-i)))) for i in range(0,B,250)])
def fitall(a,sigma,label,offset=None):
 x=(a.cycle.to_numpy()-lo)/span;y=a.oc.to_numpy();out=[];scans={};fits={}
 for name in names:
  sc=Scan(x,sigma,name,offset);f=sc.fit(y);b=sc.fit(y,True);stat=f['chi']-b['chi'];null=sc.sim(f['mu']);p=(1+(null>=stat).sum())/(len(null)+1);row=dict(dataset=label,model=name,n=len(y),chi_null=f['chi'],chi_break=b['chi'],delta_chi=stat,p=p,threshold=np.quantile(null,.95),period_null=f['period'],period_break=b['period'],break_cycle=lo+span*b['tau'],jump_s=b['beta'][-1]/span*86400,eta_mid=np.interp(.5,taus,sc.rel[f['i']]),info_mid=np.interp(.5,taus,sc.info[f['i']]),bic_null=f['chi']+(sc.k+('P' in name))*np.log(len(y)),bic_break=b['chi']+(sc.k+('P' in name)+2)*np.log(len(y)));print(row,flush=True);out.append(row);scans[name]=sc;fits[name]=(f,b)
 return out,scans,fits
r,sc,fit=fitall(a,a.sigma.to_numpy(),'historical');r2,_,_=fitall(a,np.full(len(a),.025),'historical_uniform');joint=pd.concat([a[['cycle','oc','sigma']],s[['cycle','oc','sigma']]],ignore_index=True);r3,_,_=fitall(joint,joint.sigma.to_numpy(),'joint_offset',np.r_[np.zeros(len(a)),np.ones(len(s))]);pd.DataFrame(r+r2+r3).to_csv(OUT/'model_results.csv',index=False)
q=sc['QP'];f=fit['QP'][0];power=[];fp=[];diagnostic=[];dp=span*P*1e-5
for name in names:
 scan=sc[name];nf=fit[name][0];th=np.quantile(scan.sim(nf['mu']),.95);vals=scan.sim(f['mu']);fp.append(dict(model=name,threshold=th,rate=np.mean(vals>th)))
 for t,rel,info in zip(taus,scan.rel[nf['i']],scan.info[nf['i']]):diagnostic.append(dict(model=name,tau=t,eta=rel,information=info))
 if name=='QP':
  for delta in [0,dp/2,dp,2*dp,4*dp,8*dp]:
   v=scan.sim(f['mu'],delta);k=int((v>th).sum());n=len(v);p=k/n;z=1.95996398454;cen=(p+z*z/(2*n))/(1+z*z/n);hw=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n);power.append(dict(delta=delta,jump_seconds=delta/span*86400,rate=p,low=cen-hw,high=cen+hw))
for name,rows in [('power',power),('false_positive',fp),('diagnostic',diagnostic)]:pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False)
x=(a.cycle.to_numpy()-lo)/span;grid=np.linspace(0,(s.cycle.max()-lo)/span,500);xp=(s.cycle.to_numpy()-lo)/span;forecast=[];fig,ax=plt.subplots(figsize=(8,4.5));ax.errorbar(x*span*P/365.25,a.oc,yerr=a.sigma,fmt='.',ms=3,color='.45',alpha=.6,label='Historical');ax.scatter(xp*span*P/365.25,s.oc,marker='D',color='k',s=22,label='TESS sector means')
for name in names:
 for br in [False,True]:
  f=fit[name][int(br)];pred=X(xp,name,f['period']);gx=X(grid,name,f['period']);
  if br:pred=np.column_stack([pred,np.maximum(xp-f['tau'],0)]);gx=np.column_stack([gx,np.maximum(grid-f['tau'],0)])
  yp=pred@f['beta'];forecast.append(dict(model=name,break_model=br,rmse=np.sqrt(np.mean((yp-s.oc)**2)),bias=np.mean(yp-s.oc)))
  if not br:ax.plot(grid*span*P/365.25,gx@f['beta'],label=name)
ax.axvspan(span*P/365.25,xp.min()*span*P/365.25,color='grey',alpha=.09);ax.set(xlabel='Years since first historical epoch',ylabel='O−C (days)');ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(OUT/'oc_forecast.png',dpi=180);plt.close(fig);pd.DataFrame(forecast).to_csv(OUT/'forecast.csv',index=False)
fig,ax=plt.subplots(figsize=(7,4));
for name,g in pd.DataFrame(diagnostic).groupby('model'):ax.plot(g.tau,g.eta,label=name)
ax.set(yscale='log',xlabel='Fractional breakpoint location',ylabel='Relative independent hinge fraction');ax.legend();fig.tight_layout();fig.savefig(OUT/'identifiability.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4));pp=pd.DataFrame(power);ax.errorbar(pp.jump_seconds,pp.rate,yerr=[pp.rate-pp.low,pp.high-pp.rate],fmt='o-');ax.axvline(P*1e-5*86400,ls='--',color='gray');ax.set(xlabel='Injected period jump (s)',ylabel='Detection probability',ylim=(0,1.03));fig.tight_layout();fig.savefig(OUT/'power.png',dpi=180);plt.close(fig)
print('POWER',power,'FP',fp,'FORECAST',forecast,flush=True)
