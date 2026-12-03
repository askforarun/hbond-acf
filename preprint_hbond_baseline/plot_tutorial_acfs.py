"""Plot intermittent ACF columns only for the tutorial worked examples."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent;ROOT=OUT.parent
fig,axes=plt.subplots(1,2,figsize=(10,3.8))
for ax,name,label in zip(axes,['water','cellulose'],['Water, 300 K','Cellulose, 600 K']):
 d=ROOT/name/'tutorial_acfs';rows=list(csv.DictReader((d/'window_summary.csv').open()))
 for L in sorted({int(r['nominal_window_ps']) for r in rows}):
  group=[r for r in rows if int(r['nominal_window_ps'])==L];data=[np.loadtxt(d/f"window_{L}ps_{int(r['window_index'])}.csv",delimiter=',',skiprows=1) for r in group];t=data[0][:,0];a=np.array([x[:,1] for x in data]);mean=a.mean(0)
  line,=ax.plot(t,mean,label=f'{L} ps ({len(a)} windows)')
  if len(a)>1:
   sd=a.std(0,ddof=1);ax.fill_between(t,mean-sd,mean+sd,color=line.get_color(),alpha=.13)
 ax.set(xlabel='Lag (ps)',ylabel='Intermittent ACF',title=label);ax.set_yscale('log');ax.grid(alpha=.2);ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(OUT/'tutorial_acfs.pdf');fig.savefig(OUT/'tutorial_acfs.png',dpi=220)
