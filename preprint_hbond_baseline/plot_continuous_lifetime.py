"""Match the visual conventions of the two continuous-survival comparisons."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent;d=np.loadtxt(out.parent/'validation/lifetime_comparison/water.csv',delimiter=',',skiprows=1)
fig,ax=plt.subplots(figsize=(8,4))
ax.plot(d[:,0],d[:,1],label='Fixed-origin pooled ACF',color='C0',lw=1.5)
ax.plot(d[:,0],d[:,2],'--',label='Native MDAnalysis lifetime()',color='C1',lw=1.2)
ax.plot(d[:,0],d[:,3],':',label='MDAnalysis: matched origins and pooling',color='C2',lw=1.5)
ax.set(xlabel='Lag (ps)',ylabel='Continuous ACF',title='Same 30 ps water record, 0.008 ps frame spacing',xlim=(-.02,2.02))
ax.set_yscale('symlog',linthresh=1e-4);ax.set_ylim(-2.5e-5,1.1);ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(out/'continuous_lifetime.pdf',bbox_inches='tight',pad_inches=.12);fig.savefig(out/'continuous_lifetime.png',dpi=220,bbox_inches='tight',pad_inches=.12)
