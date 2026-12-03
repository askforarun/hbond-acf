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
  data=np.loadtxt(d/f'window_{L}ps_0.csv',delimiter=',',skiprows=1)
  ax.plot(data[:,0],data[:,1],label=f'First {L} ps')
 ax.set(xlabel='Lag (ps)',ylabel='Intermittent ACF',title=label);ax.set_yscale('log');ax.grid(alpha=.2);ax.legend(fontsize=7)
fig.tight_layout();fig.savefig(OUT/'tutorial_acfs.pdf');fig.savefig(OUT/'tutorial_acfs.png',dpi=220)
