"""Regenerate the geometric comparison figure from public result JSON."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent

def make_triplet_comparison_figure() -> None:
    import json
    import numpy as np
    from matplotlib.patches import Arc
    data = json.loads((OUT.parent / "validation/openmm_tip3p_1ns_results.json").read_text())
    native = data["comparisons"]["native_mdanalysis"]
    donor = data["comparisons"]["matched_gromacs_geometry"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.5))
    ax = axes[0]
    d, h, a = np.array([0.,0.]), np.array([1.,0.]), np.array([2.8,1.4])
    ax.plot([d[0],h[0]],[d[1],h[1]],color="#34495e",lw=2)
    ax.plot([h[0],a[0]],[h[1],a[1]],"--",color="#34495e")
    ax.plot([d[0],a[0]],[d[1],a[1]],":",color="#777777")
    for pos, label in [(d,"D"),(h,"H"),(a,"A")]:
        ax.scatter(*pos,s=65,color="#277da1",zorder=3)
        ax.annotate(label,pos,xytext=(0,-20),textcoords="offset points",ha="center",fontsize=12)
    alpha = np.degrees(np.arctan2(a[1],a[0]))
    theta = np.degrees(np.arctan2(a[1],a[0]-h[0]))
    ax.add_patch(Arc(d,1.25,1.25,theta1=0,theta2=alpha,color="#f3722c",lw=2))
    ax.add_patch(Arc(h,.8,.8,theta1=theta,theta2=180,color="#3a7d44",lw=2))
    ax.text(.69,.13,r"$\alpha$",color="#f3722c",fontsize=14)
    ax.text(.95,.49,r"$\beta$",color="#3a7d44",fontsize=14)
    ax.text(.1,-.75,r"Donor: $\alpha\leq30^\circ$"+"\n"+r"Hydrogen: $\beta>150^\circ$",fontsize=11)
    ax.set_aspect("equal"); ax.set_xlim(-.3,3.2); ax.set_ylim(-1.,1.9); ax.axis("off")
    ax.set_title("a  Angle vertex defines the contact",loc="left",fontsize=11)
    ax=axes[1]
    ax.set_yscale('log')
    for x, result in enumerate([native,donor]):
        for offset, key, color in [(-.18,'gromacs_only','#34495e'),(.18,'mdanalysis_only','#f3722c')]:
            count=result[key]
            if count:
                ax.bar(x+offset,count,width=.32,color=color,
                       label=('GROMACS only' if key=='gromacs_only' else 'MDAnalysis only') if x==0 else None)
            elif x==0:
                ax.plot([],[],color=color,lw=8,label='MDAnalysis only')
            ax.text(x+offset,max(1,count)*1.5,f'{count:,}',ha='center',fontsize=9)
    ax.set_xticks([0,1],['Hydrogen-angle\ncomparison','Matched donor-angle\ncomparison'])
    ax.set_ylim(.5,3e7);ax.set_ylabel('Source-specific events (log scale)')
    ax.legend(frameon=False,fontsize=9)
    ax.spines[["top","right"]].set_visible(False)
    ax.set_title('b  Exact set differences; zero counts labeled',loc='left',fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT/"triplet_comparison.pdf",bbox_inches="tight")
    fig.savefig(OUT/"triplet_comparison.png",dpi=300,bbox_inches="tight")
    plt.close(fig)



if __name__=='__main__': make_triplet_comparison_figure()
