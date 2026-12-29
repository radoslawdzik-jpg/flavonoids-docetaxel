from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[2]/'data/processed/du145_biological_means.csv')
parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[2]/'outputs/phase9')
args=parser.parse_args()
P=args.out.resolve(); P.mkdir(parents=True,exist_ok=True)
D=pd.read_csv(args.input)
assert len(D)==360 and not D.duplicated(list(D.columns[:-1])).any()
rows=[]; pars=[]; hold=[]
x=np.array([0,10,25,50,100.]); models=['Hill–Bliss','Interaction','Training mean']
def fit(g, omit=None):
 m=g.groupby(['docetaxel_nM','flavonoid_conc_uM']).response_pct.mean().unstack(); assert m.shape==(2,5)
 y=m.loc[0].to_numpy(); z=m.loc[10].to_numpy(); v=y[0]; d=z[0]; mask=x!=omit if omit is not None else np.ones(5,bool)
 def hill(c,p): return p[0]+(v-p[0])/(1+(c/p[1])**p[2])
 r=least_squares(lambda p:hill(x[mask],p)-y[mask],[max(0,min(y[mask])*.75),35,1.2],bounds=([0,.1,.2],[v,1000,6]),max_nfev=3000,ftol=1e-10,xtol=1e-10,gtol=1e-10)
 b=hill(x,r.x)*d/v; use=mask & (x>0); residual=z[use]-b[use]; c=x[use]
 s=least_squares(lambda p:np.r_[p[0]*c/(p[1]+c)-residual,.15*p[0]],[np.clip(residual.mean(),-100,100),35],bounds=([-100,1],[100,500]),max_nfev=2000)
 assert r.success and s.success
 return b,b+s.x[0]*x/(s.x[1]+x),z,v,d,r.x,s.x,np.sum(s.fun**2)
for key,g in D.groupby(['compound','time_h','assay']):
 label=' '.join(map(str,key)); assert len(g)==30
 for i in [1,2,3]:
  train=g[g.bio_experiment!=i]; test=g[g.bio_experiment==i]; assert set(train.bio_experiment)==({1,2,3}-{i})
  b,p,z,v,d,h,a,obj=fit(train); obs=test[test.docetaxel_nM==10].sort_values('flavonoid_conc_uM').response_pct.to_numpy(); assert len(obs)==5
  pars.append(dict(profile=label,heldout_bio=i,training_bios=';'.join(map(str,sorted(set(train.bio_experiment)))),V0=v,DTX=d,B=h[0],C50=h[1],h=h[2],A=a[0],K=a[1],objective=obj,A_boundary=min(abs(a[0]+100),abs(a[0]-100))/200<1e-5,K_boundary=min(abs(a[1]-1),abs(a[1]-500))/499<1e-5))
  for model,pred in zip(models,[b,p,z]):
   for c,o,q in zip(x[1:],obs[1:],pred[1:]):rows.append(dict(profile=label,compound=key[0],time_h=key[1],assay=key[2],heldout_bio=i,concentration_uM=c,model=model,observed_pct=o,predicted_pct=q,error_pp=q-o))
 for c in x[1:-1]:
  b,p,z,*_=fit(g,c); j=np.where(x==c)[0][0];hold.append([b[j]-z[j],p[j]-z[j]])
R=pd.DataFrame(rows); Q=pd.DataFrame(pars); assert len(R)==432 and len(Q)==36
out=[]
for scope,keys in [('overall',['model']),('profile',['profile','model']),('fold',['heldout_bio','model']),('profile_fold',['profile','heldout_bio','model'])]:
 for _,g in R.groupby(keys):
  e=g.error_pp.to_numpy(); out.append(dict(scope=scope,**{k:g[k].iloc[0] for k in keys},n=len(e),RMSE=np.sqrt(np.mean(e**2)),MAE=np.mean(abs(e)),median_AE=np.median(abs(e)),bias=np.mean(e),max_AE=max(abs(e))))
S=pd.DataFrame(out)
for name,df in [('Table_S16_Combination_LOBO_Predictions',R),('Table_S17_Combination_LOBO_Performance',S),('Table_S18_Combination_LOBO_Parameters',Q)]:df.to_csv(P/(name+'.csv'),index=False)
print(S[S.scope=='overall'].to_string(index=False));print(S[S.scope=='fold'].to_string(index=False));print(Q[['A','K','A_boundary','K_boundary']].describe(include='all'));print('concentration holdout audit',np.sqrt(np.mean(np.array(hold)**2,axis=0)))
plt.rcParams.update({'font.size':9,'pdf.fonttype':42});fig,ax=plt.subplots(2,2,figsize=(10,8),layout='constrained')
for j,m in enumerate(models[:2]):
 g=R[R.model==m]; a=ax[0,j];a.scatter(g.observed_pct,g.predicted_pct,s=14,alpha=.65);a.plot([0,90],[0,90],'k--',lw=.8);a.set(xlim=(0,90),ylim=(0,90),xlabel='Observed response (%)',ylabel='Predicted response (%)',title=f'{chr(65+j)}  {m}');a.set_aspect('equal')
t=S[S.scope=='profile'].pivot(index='profile',columns='model',values='RMSE')[models];t.plot.barh(ax=ax[1,0],width=.8);ax[1,0].set(xlabel='RMSE (percentage points)',ylabel='',title='C  Profile-level prediction errors');ax[1,0].legend(fontsize=8)
for i,g in Q.groupby('heldout_bio'):ax[1,1].scatter(g.K,g.A,label=f'Holdout {i}',alpha=.75)
ax[1,1].set(xscale='log',xlabel='K (µM)',ylabel='A (percentage points)',title='D  Interaction parameters');ax[1,1].legend(fontsize=8)
fig.savefig(P/'Figure_S3_Combination_LOBO_Validation.pdf');fig.savefig(P/'Figure_S3_Combination_LOBO_Validation.png',dpi=300)
