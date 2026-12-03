from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent;d=np.loadtxt(out.parent/'validation/lifetime_comparison/water.csv',delimiter=',',skiprows=1)
fig,axs=plt.subplots(2,1,figsize=(7,5),sharex=True,gridspec_kw={'height_ratios':[3,1]})
axs[0].plot(d[:,0],d[:,1],label='Application: fixed origins, pooled');axs[0].plot(d[:,0],d[:,2],'--',label='MDAnalysis lifetime(): native');axs[0].plot(d[:,0],d[:,3],':',label='MDAnalysis: matched origins and pooling');axs[0].set(ylabel='Continuous ACF');axs[0].legend(fontsize=8)
axs[1].plot(d[:,0],d[:,2]-d[:,1]);axs[1].axhline(0,color='k',lw=.5);axs[1].set(xlabel='Lag (ps)',ylabel='Native − app')
for ax in axs:ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(out/'continuous_lifetime.pdf');fig.savefig(out/'continuous_lifetime.png',dpi=220)
