"""Regenerate the geometric comparison figure from the native comparison summary."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent

def make_triplet_comparison_figure() -> None:
    import json
    import numpy as np
    from matplotlib.patches import Arc
    data = json.loads((OUT.parent / "validation/native_gromacs/summary.json").read_text())
    native = data["comparisons"]["native_mdanalysis"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5))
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
    ax.text(.1,-1.15,r"Donor: $\alpha\leq30^\circ$"+"\n"+r"Hydrogen: $\beta>150^\circ$",fontsize=11)
    ax.set_aspect("equal"); ax.set_xlim(-.3,3.2); ax.set_ylim(-1.9,1.9); ax.axis("off")
    ax.set_title("a  Angle vertex defines the contact",loc="left",fontsize=11)
    ax = axes[1]
    counts = [native['reference'], native['comparison']]
    positions = [1, 0]
    ax.barh(positions, counts, height=.5, color=['#34495e', '#f3722c'])
    for y, count in zip(positions, counts):
        ax.annotate(f'{count:,}', (count, y), xytext=(6, 0),
                    textcoords='offset points', va='center', fontsize=10)
    ax.set_yticks(positions, ['GROMACS', 'MDAnalysis'])
    ax.set_xlim(0, max(counts)*1.3)
    ax.set_ylim(-.65, 1.65)
    ax.set_xticks([0, 2e6, 4e6, 6e6, 8e6, 10e6], ['0', '2', '4', '6', '8', '10'])
    ax.set_xlabel('Detected frame–triplet events (millions)')
    ax.text(0, -.25,
            'All MDAnalysis events are shared;\n'
            f"GROMACS detects {native['gromacs_only']:,} additional events.",
            transform=ax.transAxes, fontsize=9, va='top')
    ax.spines[['top', 'right']].set_visible(False)
    ax.set_title('b  Total events under native definitions', loc='left', fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT/"triplet_comparison.pdf",bbox_inches="tight")
    fig.savefig(OUT/"triplet_comparison.png",dpi=300,bbox_inches="tight")
    plt.close(fig)



if __name__=='__main__': make_triplet_comparison_figure()
