from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[2]/'data/processed/du145_biological_means.csv')
parser.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[2]/'outputs/hill_stability')
args=parser.parse_args()
P=args.out.resolve(); P.mkdir(parents=True,exist_ok=True)
D=pd.read_csv(args.input); D=D[D.docetaxel_nM.eq(0)]
rows=[]; starts=[]; profiles=[]; curves=[]; summaries=[]
params=['B','C50','h']; grid=np.linspace(0,100,201)
def hill(x,t,p):
 b,e,h=p; return b+(t-b)/(1+(x/e)**h)
def fit(x,y,start=None,fixed=None):
 t=y[x==0][0]; lo=np.array([0,.1,.2]); hi=np.array([t,1000,6]); s=np.array([max(0,min(y)*.75),35,1.2] if start is None else start,dtype=float); free=np.ones(3,bool)
 if fixed is not None: j,v=fixed; free[j]=False;s[j]=v
 def unpack(z):
  p=s.copy();p[free]=z;return p
 r=least_squares(lambda z:hill(x,t,unpack(z))-y,np.clip(s[free],lo[free],hi[free]),bounds=(lo[free],hi[free]),max_nfev=3000,ftol=1e-10,xtol=1e-10,gtol=1e-10)
 p=unpack(r.x);return t,p,float(np.sum(r.fun**2)),r.success
for key,g in D.groupby(['compound','time_h','assay']):
 m=g.pivot(index='bio_experiment',columns='flavonoid_conc_uM',values='response_pct').sort_index(axis=1);x=m.columns.to_numpy(float);y=m.mean().to_numpy();assert m.shape==(3,5) and np.array_equal(x,[0,10,25,50,100]); label=f'{key[0]} {key[1]}h {key[2]}'
 base=fit(x,y);t,p,sse,_=base
 def record(kind,fold,xx,yy,res,held=None):
  tt,pp,ss,ok=res; b,e,h=pp; ic=e*((tt-b)/(50-b)-1)**(1/h) if b<50<tt else np.nan;ic=ic if ic<=100 else np.nan
  pred=hill(grid,tt,pp); diff=pred-hill(grid,t,p); upper=np.array([tt,1000,6]);lower=np.array([0,.1,.2]); hit=(np.minimum(abs(pp-lower),abs(pp-upper))/(upper-lower)<1e-5)
  rows.append(dict(profile=label,scenario=kind,fold=fold,top=tt,B=b,C50=e,h=h,IC50=ic,SSE=ss,success=ok,bound_B=hit[0],bound_C50=hit[1],bound_h=hit[2],curve_RMSE=np.sqrt(np.mean(diff**2)),curve_max_abs=np.max(abs(diff)),heldout_error=held));curves.append((label,kind,fold,pred))
 record('pooled','all',x,y,base)
 for i in m.index:
  record('biological',str(i),x,m.loc[i].to_numpy(),fit(x,m.loc[i].to_numpy())); yy=m.drop(i).mean().to_numpy(); rr=fit(x,yy);record('LOBO',str(i),x,yy,rr,np.sqrt(np.mean((hill(x,rr[0],rr[1])-m.loc[i].to_numpy())**2)))
 for c in x[1:]:
  mask=x!=c;rr=fit(x[mask],y[mask]);record('concentration',str(c),x[mask],y[mask],rr,float(hill(np.array([c]),rr[0],rr[1])[0]-y[~mask][0]))
 for b in [0,t*.5,t*.9]:
  for e in [5,50,500]:
   for h in [.3,1.2,4]:
    rr=fit(x,y,[b,e,h]);starts.append(dict(profile=label,start_B=b,start_C50=e,start_h=h,B=rr[1][0],C50=rr[1][1],h=rr[1][2],SSE=rr[2],success=rr[3]))
 for j,vals in enumerate([np.linspace(0,t,41),np.geomspace(.1,1000,61),np.geomspace(.2,6,41)]):
  for v in np.unique(np.r_[vals,p[j]]):
   rr=fit(x,y,p,(j,v));profiles.append(dict(profile=label,parameter=params[j],fixed_value=v,SSE=rr[2],delta_SSE=rr[2]-sse,success=rr[3]))
R=pd.DataFrame(rows); M=pd.DataFrame(starts); Q=pd.DataFrame(profiles)
for label,g in R.groupby('profile'):
 for par in params:
  d=dict(profile=label,parameter=par,pooled=g[g.scenario.eq('pooled')][par].iloc[0]);
  for k in ['biological','LOBO','concentration']:
   a=g[g.scenario.eq(k)];d[k+'_min']=a[par].min();d[k+'_max']=a[par].max();d[k+'_boundary_n']=a['bound_'+par].sum()
  summaries.append(d)
S=pd.DataFrame(summaries)
for name,df in [('hill_fits',R),('hill_parameter_stability',S),('hill_multistart_diagnostics',M),('hill_profile_SSE',Q)]:df.to_csv(P/(name+'.csv'),index=False)
plt.rcParams.update({'font.size':9,'pdf.fonttype':42});fig,axs=plt.subplots(4,3,figsize=(11,11),sharex=True,sharey=True)
for ax,(label,g) in zip(axs.flat,R.groupby('profile')):
 for l,k,f,v in curves:
  if l==label and k=='concentration':ax.plot(grid,v,color='#d97706',alpha=.55,lw=1)
  if l==label and k=='biological':ax.plot(grid,v,color='#2563eb',alpha=.45,lw=1)
 for l,k,f,v in curves:
  if l==label and k=='pooled':ax.plot(grid,v,color='black',lw=2)
 comp,time,assay=label.split(); gg=D[(D.compound==comp)&(D.time_h==int(time[:-1]))&(D.assay==assay)].groupby('flavonoid_conc_uM').response_pct.agg(['mean','std']);ax.errorbar(gg.index,gg['mean'],yerr=gg['std'],fmt='o',color='black',ms=3,capsize=2);ax.set_title(label);ax.axhline(50,color='gray',ls=':',lw=.7);ax.set_ylim(0,110)
from matplotlib.lines import Line2D
fig.legend([Line2D([0],[0],color=c) for c in ['black','#2563eb','#d97706']],['Pooled fit','Individual biological fits','Concentration omission fits'],loc='upper center',ncol=3,frameon=False);fig.supxlabel('Flavonoid concentration (µM)');fig.supylabel('Response (% of control)');fig.tight_layout(rect=(.03,.03,1,.95));fig.savefig(P/'Hill_prediction_stability.pdf');fig.savefig(P/'Hill_prediction_stability.png',dpi=300);plt.close(fig)
from openpyxl import Workbook
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
w=Workbook();w.remove(w.active)
for name,df in [('Parameter summary',S),('All fits',R),('Multistart',M),('Profile SSE',Q),('Input means',D)]:
 ws=w.create_sheet(name);ws.append(list(df.columns));
 for row in df.itertuples(index=False,name=None):ws.append([None if pd.isna(v) else v for v in row])
 ws.freeze_panes='B2';ws.auto_filter.ref=ws.dimensions
 for c in ws[1]:c.fill=PatternFill('solid',fgColor='183B56');c.font=Font(color='FFFFFF',bold=True)
 for col in ws.columns:
  ws.column_dimensions[col[0].column_letter].width=min(35,max(13,len(str(col[0].value))+2));
  for c in col[1:]:
   if isinstance(c.value,float):c.number_format='0.0000'
w.save(P/'Hill_parameter_stability.xlsx')
print(R.groupby('scenario')[['curve_RMSE','curve_max_abs','heldout_error']].agg(['median','max']).to_string());print(R.groupby('scenario')[['bound_B','bound_C50','bound_h','success']].sum());print(R[R.scenario.eq('pooled')][['profile','B','C50','h','IC50']].to_string(index=False));print('multistart success',M.success.sum(),len(M),'profile success',Q.success.sum(),len(Q));print('SSE spread',M.groupby('profile').SSE.agg(lambda x:x.max()-x.min()).max())
