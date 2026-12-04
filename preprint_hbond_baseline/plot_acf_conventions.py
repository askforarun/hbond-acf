from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path(__file__).resolve().parent
fig,axes=plt.subplots(1,2,figsize=(10,3.8))
for ax,name,title in zip(axes,['water','cellulose'],['Water, 300 K','Cellulose, 600 K']):
 d=np.loadtxt(out.parent/name/'paired_acfs/comparison.csv',delimiter=',',skiprows=1)
 ax.plot(d[:,0],d[:,1],label='Endpoint-only intermittent');ax.plot(d[:,0],d[:,2],'--',label='Continuous survival');ax.set(title=title,xlabel='Lag (ps)',ylabel='ACF',ylim=(-.02,1.02));ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(out/'acf_conventions.pdf',bbox_inches='tight');fig.savefig(out/'acf_conventions.png',dpi=220,bbox_inches='tight')
