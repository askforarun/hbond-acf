"""Controlled comparison of fixed and lag-dependent origin lists."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261204);N=400;M=40;R=250;p=.2;lam=np.exp(-1/12)
lags=np.unique(np.r_[np.arange(0,381,10),390,395,399]);values={k:[] for k in ['available','fixed_half','fixed_long']}
for rep in range(R):
 h=np.zeros((N,M),dtype=bool);h[0]=rng.random(M)<p
 for t in range(1,N):h[t]=rng.random(M)<np.where(h[t-1],p+(1-p)*lam,p*(1-lam))
 for key,L in [('available',None),('fixed_half',200),('fixed_long',360)]:
  curve=[]
  for lag in lags:
   if L is not None and lag>L:curve.append(np.nan);continue
   count=N-lag if L is None else N-L
   a=h[:count];den=a.sum();curve.append(np.logical_and(a,h[lag:lag+count]).sum()/den if den else np.nan)
  values[key].append(curve)
fig,axs=plt.subplots(1,3,figsize=(12,3.6)); colors=['C0','C1','C2'];labels=['All available origins at each lag','Fixed origins, L=N/2','Fixed origins, L=0.9N']
report=dict(seed=20261204,frames=N,triplets=M,independent_records=R,p=p,correlation_scale_frames=12,notes='Independent stationary Markov triplets. SD across independent records, not confidence intervals. Fixed L=360 is diagnostic only and outside application half-window rule.',results={})
for (key,arr),c,label in zip(values.items(),colors,labels):
 a=np.array(arr);valid=~np.isnan(a).all(axis=0);t=lags[valid];mean=a[:,valid].mean(0);sd=a[:,valid].std(0,ddof=1)
 axs[0].plot(t,mean,label=label,color=c);axs[0].fill_between(t,mean-sd,mean+sd,alpha=.12,color=c)
 count=N-t if key=='available' else np.full(len(t),N-(200 if key=='fixed_half' else 360));axs[1].plot(t,count,color=c,label=label);axs[2].plot(t,sd,color=c,label=label)
 report['results'][key]=dict(lags=t.tolist(),mean=mean.tolist(),SD=sd.tolist(),origins=count.tolist())
axs[0].plot(lags,p+(1-p)*lam**lags,'k--',label='Population intermittent ACF');axs[0].set(xlabel='Lag (frames)',ylabel='Intermittent ACF',title='Mean ± record-to-record SD');axs[0].legend(fontsize=6)
axs[1].set(xlabel='Lag (frames)',ylabel='Time origins',title='Number of contributing origins');axs[2].set(xlabel='Lag (frames)',ylabel='SD across independent records',title='Sampling variability')
for ax in axs:ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(OUT/'origin_sampling.pdf');fig.savefig(OUT/'origin_sampling.png',dpi=200)
(OUT/'origin_sampling_results.json').write_text(json.dumps(report,indent=2)+'\n')
