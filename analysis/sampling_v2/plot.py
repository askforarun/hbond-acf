"""Draw the new sampling, lifetime, lag-limit and measured-memory examples."""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
if __package__:
    from .export_curves import coordinate_storage_estimate
else:
    from export_curves import coordinate_storage_estimate

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_DATA = ROOT/'data/sampling_v2'
OUT = ROOT/'preprint_hbond_baseline'
COLORS = plt.cm.viridis(np.linspace(.08,.9,6))
STRIDES = [1,2,5,10,25,50]


def save(fig, stem):
    fig.savefig(OUT/f'{stem}.pdf', bbox_inches='tight')
    fig.savefig(OUT/f'{stem}.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def main():
    global DATA, OUT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=DEFAULT_DATA,
                        help='Bundled curve tables; no trajectories are required to redraw figures')
    parser.add_argument('--output-dir', type=Path, default=OUT)
    args = parser.parse_args()
    DATA, OUT = args.data_dir.resolve(), args.output_dir.resolve()
    OUT.mkdir(parents=True, exist_ok=True)
    manifest_path = DATA/'SHA256.json'
    if manifest_path.exists():
        for relative, expected in json.loads(manifest_path.read_text()).items():
            # This derived budget is computed below, so a saved copy is optional.
            if relative == 'memory/coordinate_storage_estimate.json' and not (DATA/relative).exists():
                continue
            if hashlib.sha256((DATA/relative).read_bytes()).hexdigest() != expected:
                raise ValueError(f'Figure input checksum mismatch: {relative}')
    summaries = {name: json.loads((DATA/name/'summary.json').read_text()) for name in ['water','cellulose']}
    half_lag_compliance = {}
    for name, summary in summaries.items():
        verified = []
        for row in summary['resolution']:
            nframes = len(range(0,summary['analyzed_frames_at_full_resolution'],row['stride']))
            limit = ((nframes-1)//2)*row['analyzed_frame_interval_ps']
            actual = row['sampling']['max_time_ps']
            if actual > limit+1e-6:
                raise AssertionError('Resolution example exceeds the tutorial half-lag limit')
            verified.append(dict(stride=row['stride'], max_time_ps=actual, half_lag_limit_ps=limit))
        half_lag_compliance[name] = verified
    resolution_checks = {}
    area_decomposition = {}
    for name in ['water', 'cellulose']:
        fine = np.loadtxt(DATA/name/'stride_1.csv', delimiter=',', skiprows=1)
        checks = []
        components = []
        for stride in STRIDES[1:]:
            coarse = np.loadtxt(DATA/name/f'stride_{stride}.csv', delimiter=',', skiprows=1)
            diff = float(np.max(np.abs(coarse[:,2]-fine[::stride,2])))
            continuous_excess = float(np.min(coarse[:,1]-fine[::stride,1]))
            if diff > 1e-7 or continuous_excess < -1e-7:
                raise AssertionError('Matched-origin subsampling check failed')
            fine_area = float(np.sum(np.diff(fine[:,0])*(fine[:-1,1]+fine[1:,1])/2))
            thinned_area = float(np.sum(np.diff(coarse[:,0])*(fine[::stride,1][:-1]+fine[::stride,1][1:])/2))
            coarse_area = float(np.sum(np.diff(coarse[:,0])*(coarse[:-1,1]+coarse[1:,1])/2))
            missed_breaks = coarse_area-thinned_area
            quadrature = thinned_area-fine_area
            components.append(dict(stride=stride, fine_area_ps=fine_area,
                fine_curve_integrated_on_coarse_grid_ps=thinned_area,
                coarse_curve_area_ps=coarse_area, missed_break_component_ps=missed_breaks,
                coarse_grid_component_ps=quadrature,
                missed_break_share_percent=100*missed_breaks/(coarse_area-fine_area)))
            checks.append(dict(stride=stride, max_intermittent_difference_at_common_times=diff,
                               minimum_continuous_excess_at_common_times=continuous_excess))
        resolution_checks[name] = checks
        area_decomposition[name] = components
    fig, axes = plt.subplots(2,2,figsize=(10,7),sharey=True)
    for row, name in enumerate(['water','cellulose']):
        for color,stride in zip(COLORS, STRIDES):
            table = np.loadtxt(DATA/name/f'stride_{stride}.csv',delimiter=',',skiprows=1)
            label = f'{stride*4} fs'
            for col,index in [(0,2),(1,1)]:
                limit = .25 if col==0 else .8
                mask = table[:,0] <= limit+1e-6
                axes[row,col].plot(table[mask,0],table[mask,index],color=color,label=label,
                    marker='o' if stride>=5 else None,markersize=3,lw=1.3)
        for col,title in enumerate(['Intermittent correlation','Continuous survival']):
            ax=axes[row,col]
            ax.set(title=f'{name.capitalize()}: {title}',xlabel='Time (ps)',ylabel='ACF',ylim=(-.02,1.02))
            ax.set_xlim(0,.25 if col==0 else .8)
            ax.grid(alpha=.2)
            ax.legend(fontsize=8,ncol=2)
    fig.tight_layout();save(fig,'sampling_resolution')

    fig, axes=plt.subplots(1,2,figsize=(9,3.4))
    for ax,name in zip(axes,['water','cellulose']):
        table=np.loadtxt(DATA/name/'resolution_summary.csv',delimiter=',',skiprows=1)
        ax.plot(1000*table[:,0],table[:,1],'-o',color='#277da1')
        ax.set(xscale='log',xlabel='Analysed frame interval (fs)',ylabel='Continuous-survival area, 0–2 ps (ps)',title=name.capitalize())
        ax.set_xticks([4,8,20,40,100,200],['4','8','20','40','100','200'])
        ax.grid(alpha=.2)
    fig.tight_layout();save(fig,'sampling_lifetime')

    table=np.loadtxt(DATA/'water/full_lag.csv',delimiter=',',skiprows=1)
    cutoff=table[-1,0]/2
    retained=table[:,0]<=cutoff
    fig,axes=plt.subplots(2,1,figsize=(8,5),sharex=True,gridspec_kw={'height_ratios':[2,1]})
    axes[0].plot(table[:,0],table[:,1],color='#999999',lw=1,label='Full lag range')
    axes[0].plot(table[retained,0],table[retained,1],color='#277da1',lw=1.5,label='Retained half-record range')
    axes[0].set(ylabel='Intermittent ACF',ylim=(0,1.02));axes[0].legend(fontsize=9)
    inset=axes[0].inset_axes([.46,.30,.50,.35])
    inset.plot(table[:,0],table[:,1],color='#999999',lw=.8)
    inset.plot(table[retained,0],table[retained,1],color='#277da1',lw=1)
    inset.axvline(cutoff,color='#f3722c',ls='--')
    inset.set(xlim=(12,30),ylim=(0,.015),title='Tail detail')
    inset.tick_params(labelsize=8);inset.grid(alpha=.2)

    axes[1].step(table[:,0],table[:,2],where='post',color='#34495e')
    axes[1].set(xlabel='Time (ps)',ylabel='Scheduled origins',ylim=(0,32))
    for ax in axes:
        ax.axvline(cutoff,color='#f3722c',ls='--',label='Half-record limit');ax.grid(alpha=.2)
    fig.tight_layout();save(fig,'half_lag')

    memory={}
    for name in ['water','cellulose']:
        for mode in ['reader','memory']:
            memory[name,mode]=json.loads((DATA/'memory'/f'{name}_{mode}.json').read_text())
        if not np.allclose(memory[name,'reader']['continuous'],memory[name,'memory']['continuous'],rtol=0,atol=1e-7):
            raise AssertionError('Storage mode changed the native continuous ACF')
    estimate=coordinate_storage_estimate()
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.6),gridspec_kw={'width_ratios':[1,1.15]})
    ax=axes[0]
    for offset,mode,label,color in [(-.18,'reader','Trajectory reader','#277da1'),(.18,'memory','All coordinates in RAM','#f3722c')]:
        heights=[memory[name,mode]['peak_rss_after_analysis_bytes']/2**30 for name in ['water','cellulose']]
        bars=ax.bar(np.arange(2)+offset,heights,width=.34,label=label,color=color)
        ax.bar_label(bars,fmt='%.2f',padding=3,fontsize=8)
    ax.set_xticks([0,1],['Water\n1,560 atoms','Cellulose\n5,472 atoms'])
    ax.set(ylabel='Peak process RSS (GiB)',title='a  Measured short-pass workflows')
    ax.set_ylim(0,max(memory[name,mode]['peak_rss_after_analysis_bytes']/2**30 for name in ['water','cellulose'] for mode in ['reader','memory'])*1.35)
    ax.legend(fontsize=8)
    ax=axes[1]
    gib=estimate['coordinate_payload_bytes']/2**30
    ax.barh([0],[gib],height=.45,color='#dddddd',edgecolor='#444444',hatch='///')
    ax.text(gib+4,0,f'{gib:.1f} GiB\n({estimate["coordinate_payload_bytes"]/1e9:.0f} GB)',va='center',fontsize=10)
    ax.set_yticks([0],['350,000 atoms\n75,000 frames'])
    ax.set(xlim=(0,gib*1.4),ylim=(-.6,.6),xlabel='Float32 position payload only (GiB)',
           title='b  Estimated coordinate storage: 300 ps at 4 fs')
    ax.spines[['top','right']].set_visible(False)
    fig.tight_layout();save(fig,'memory_use')

    shares = {name: area_decomposition[name][-1]['missed_break_share_percent'] for name in ['water','cellulose']}
    (OUT/'decomposition_text.tex').write_text(
        'At 200~fs, the missed-break component accounts for approximately '
        f"{shares['water']:.1f}\\% of the area increase in water and {shares['cellulose']:.1f}\\% in cellulose; "
        'the remaining increase is the coarse-grid integration component, relative to the available 4~fs curve.\n')
    rows=[]
    for stride in STRIDES:
        values=[summaries[name]['resolution'][STRIDES.index(stride)] for name in ['water','cellulose']]
        rows.append(f"{stride*4} & {values[0]['continuous_area_0_to_2ps']:.5f} & {values[0]['area_change_percent_vs_4fs']:+.1f} & {values[1]['continuous_area_0_to_2ps']:.5f} & {values[1]['area_change_percent_vs_4fs']:+.1f} \\\\")
    (OUT/'lifetime_rows.tex').write_text('\n'.join(rows)+'\n')
    rows=[]
    for name in ['water','cellulose']:
        a,b=memory[name,'reader'],memory[name,'memory']
        rows.append(f"{name.capitalize()} & {a['peak_rss_after_analysis_bytes']/2**30:.2f} & {b['peak_rss_after_analysis_bytes']/2**30:.2f} & {a['position_payload_bytes']/2**30:.2f} \\\\")
    (OUT/'memory_rows.tex').write_text('\n'.join(rows)+'\n')
    report=dict(coordinate_storage_estimate=estimate,area_decomposition=area_decomposition,half_lag_compliance=half_lag_compliance,full_lag_exception='Explicitly labelled diagnostic only',resolution_checks=resolution_checks,continuous_lifetime=summaries,memory_records=[v for v in memory.values()],
                storage_mode_acfs_match_to_absolute_tolerance=1e-7)
    (OUT/'results_summary.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':main()
