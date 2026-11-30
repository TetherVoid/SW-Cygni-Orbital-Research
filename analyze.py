import numpy as np, pandas as pd, zipfile, re, pathlib, sys
from scipy.stats import theilslopes
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else pathlib.Path(__file__).resolve().parent.parent
OUT=pathlib.Path(__file__).resolve().parent
P=4.5729841; T0=2433160.6690

def header(b,start):
    h={}
    for i in range(start,len(b),80):
        s=b[i:i+80].decode('ascii'); k=s[:8].strip()
        if k=='END': return h, ((i+80+2879)//2880)*2880
        if s[8:10]=='= ': h[k]=s[10:].split('/')[0].strip().strip("'").strip()
    raise ValueError('no END')
def readfits(b):
    h,o=header(b,0); assert h['NAXIS']=='0' and h['SIMDATA']=='F'
    h2,o=header(b,o); assert h2['XTENSION']=='BINTABLE' and h2['TIMESYS']=='TDB'
    fmt={'D':'>f8','E':'>f4','J':'>i4','I':'>i2','B':'u1','K':'>i8'}
    fields=[]
    for j in range(1,int(h2['TFIELDS'])+1):
        f=h2[f'TFORM{j}']; assert f in fmt, f
        fields.append((h2[f'TTYPE{j}'],fmt[f]))
    dt=np.dtype(fields); assert dt.itemsize==int(h2['NAXIS1'])
    a=np.frombuffer(b,dtype=dt,count=int(h2['NAXIS2']),offset=o)
    return h,h2,a

def historical():
    d=pd.read_csv(ROOT/'SW_Cyg_table_0.csv'); x=d.Cycle.values; y=d['O-C'].values
    d['decoded_JD']=d.JD-21600000; d['identity_error_d']=d.decoded_JD-(T0+P*x+y)
    d['accepted']=abs(d.identity_error_d)<.001
    d.to_csv(OUT/'historical_audit.csv',index=False)
    d=d[d.accepted].copy(); d['sigma']=np.where(d.Error.between(.00001,.099),np.maximum(d.Error,.003),.02)
    # group repeats as one timing, retain conservative maximum uncertainty (not independent)
    rows=[]
    for e,g in d.groupby('Cycle'):
        rows.append((e,g['O-C'].median(),g.sigma.max(),len(g)))
    a=pd.DataFrame(rows,columns=['cycle','oc','sigma','n_reports']); a.to_csv(OUT/'historical_clean.csv',index=False); return a

def extract():
    rows=[]; plot=[]
    with zipfile.ZipFile(ROOT/'SW_Cyg_TESS.zip') as z:
        for name in sorted(z.namelist()):
            if not name.endswith('.fits'): continue
            h,h2,a=readfits(z.read(name)); assert h['TICID']=='185403173'
            t=a['TIME'].astype(float)+float(h2['BJDREFI'])+float(h2['BJDREFF']); f=a['SAP_FLUX'].astype(float); err=a['SAP_FLUX_ERR'].astype(float)
            ok=np.isfinite(t+f+err)&(err>0)&(a['QUALITY']==0); t,f,err=t[ok],f[ok],err[ok]; scale=np.median(f); f/=scale; err/=scale
            phase=((t-T0)/P)%1; print('sector',h['SECTOR'],len(t),'phase min',phase[np.argmin(f)],'range',np.quantile(f,[0,.01,.5,1]),flush=True)
            plot.append((int(h['SECTOR']),phase,f))
            # find primary phase from robust phase-binned median, then secondary near +0.5
            bins=np.linspace(0,1,201); med=np.array([np.median(f[(phase>=l)&(phase<r)]) if np.any((phase>=l)&(phase<r)) else np.nan for l,r in zip(bins[:-1],bins[1:])]); ph=(bins[:-1]+bins[1:])/2; pp=ph[np.nanargmin(med)]
            for typ,offset in [('primary',pp),('secondary',(pp+.5)%1)]:
                for k in range(int(np.floor((t.min()-T0)/P))-1,int(np.ceil((t.max()-T0)/P))+1):
                    pred=T0+P*(k+offset); q=abs(t-pred)<.34; tt=t[q]-pred; ff=f[q]; ee=err[q]
                    if len(tt)<100 or tt.min()>-.25 or tt.max()<.25 or np.max(np.diff(tt))>.045: continue
                    # flexible symmetric local polynomial plus linear trend. fit shift via least squares
                    # Gaussian eclipse profile with quartic exponent free? use symmetric polynomial in central window .20, quadratic + quartic + sextic with bounds on centre
                    # use Gaussian plus constant/linear/quadratic baseline over full window
                    def model(v):
                        c,depth,w,base,slope,curv=v
                        return base+slope*tt+curv*tt**2-depth*np.exp(-.5*((tt-c)/w)**2)
                    depth=max(np.median(ff[abs(tt)>.25])-np.median(ff[abs(tt)<.045]),.0001)
                    init=[0,depth,.12,np.median(ff[abs(tt)>.25]),0,0]
                    fit=least_squares(lambda v:(model(v)-ff)/ee,init,bounds=([-.14,0,.025,0,-2,-5],[.14,2,.30,2,2,5]),max_nfev=300)
                    c,dep,w,*_=fit.x; resid=ff-model(fit.x); rms=np.sqrt(np.mean(resid**2)); cov=np.linalg.pinv(fit.jac.T@fit.jac)*max(1,np.sum(fit.fun**2)/(len(tt)-6)); formal=np.sqrt(max(cov[0,0],0)); accept=fit.success and abs(c)<.12 and dep>max(5*rms,.001) and formal<.02 and .026<w<.29
                    # cycle relative to nominal ephemeris; secondary at half-cycle
                    center=pred+c; cycle=np.round((center-T0)/P-(.5 if typ=='secondary' else 0))+(.5 if typ=='secondary' else 0)
                    rows.append(dict(sector=int(h['SECTOR']),kind=typ,cycle=cycle,bjd=center,oc=center-T0-P*cycle,formal_sigma=formal,depth=dep,width=w,rms=rms,n=len(tt),accepted=accept))
    d=pd.DataFrame(rows); d.to_csv(OUT/'tess_minima.csv',index=False)
    fig,axs=plt.subplots(2,4,figsize=(12,5),sharex=True,sharey=True); 
    for ax,(sec,phase,f) in zip(axs.flat,plot): ax.scatter(phase,f,s=.25,alpha=.4);ax.set_title(f'Sector {sec}'); ax.set_xlabel('Orbital phase');ax.set_ylabel('Normalised SAP')
    axs.flat[-1].axis('off');fig.tight_layout();fig.savefig(OUT/'tess_phase.png',dpi=180);plt.close(fig)
    print(d.groupby(['kind','accepted']).size());print(d[d.accepted].groupby('kind').oc.describe()); return d

if __name__=='__main__':
    a=historical(); d=extract(); print('historical',len(a),a.cycle.min(),a.cycle.max())
