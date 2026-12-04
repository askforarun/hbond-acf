"""Stationary two-state Markov checks of intermittent and continuous ACFs.

Discrete saved-frame survival, not continuous-time first-passage survival, is tested.
"""
from pathlib import Path
import sys
import json
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hbond_acf import compute_hbond_acf_from_frames


def generate(p, tau, n, replicas, rng):
    p, tau = np.asarray(p), np.asarray(tau)
    lam = np.exp(-1/tau)
    states = np.empty((replicas,n,len(p)),dtype=bool)
    states[:,0] = rng.random((replicas,len(p))) < p
    for k in range(1,n):
        probability = p + (states[:,k-1].astype(float)-p)*lam
        states[:,k] = rng.random(probability.shape) < probability
    return states


def analytic(p, tau, lags, kind):
    p,tau=np.asarray(p),np.asarray(tau)
    lam=np.exp(-1/tau)
    lags=np.asarray(lags)[:,None]
    conditional = p+(1-p)*lam**lags if kind=='intermittent' else (p+(1-p)*lam)**lags
    return (conditional*p).sum(axis=1)/p.sum()


def frames_from_presence(h):
    triplets=[(3*i+1,3*i+2,3*i+3) for i in range(h.shape[1])]
    return [(f'frame_{k}',[t for t,v in zip(triplets,row) if v]) for k,row in enumerate(h)],triplets


def acf_checks():
    p=np.array([.2,.5,.8]); tau=np.array([2.,8.,20.])
    states=generate(p,tau,400,300,np.random.default_rng(20261204))
    results=[]
    for spacing,lag_spacing in [(1,10),(7,10),(17,20)]:
        # Independent specification: eligible origins 0..N-L-1, rounded
        # frame spacing, and the final eligible origin retained.
        origins=list(range(0,400-100,spacing))
        if origins[-1] != 400-100-1: origins.append(400-100-1)
        origins=np.asarray(origins)
        expected_lags=list(range(0,101,lag_spacing))
        if expected_lags[-1] != 100: expected_lags.append(100)
        denominator=states[:,origins].sum(axis=(1,2)).astype(float)
        for kind in ['intermittent','continuous']:
            curves=[]
            for h in states:
                frames,triplets=frames_from_presence(h)
                out=compute_hbond_acf_from_frames(frames,triplets=triplets,dt_ps=1,
                    sample_time_ps=100,origin_spacing_ps=spacing,
                    lag_spacing_ps=lag_spacing,bond_type=kind)
                curves.append(out['acf'])
            curves=np.asarray(curves)
            lags=out['time_ps']; np.testing.assert_array_equal(lags,expected_lags)
            expected=analytic(p,tau,lags,kind)
            # Independent matrix reference using independently constructed origins.
            reference=[]
            for h in states:
                values=[]
                for lag in lags.astype(int):
                    future=h[origins+lag] if kind=='intermittent' else np.array(
                        [h[o:o+lag+1].all(axis=0) for o in origins])
                    values.append(np.logical_and(h[origins],future).sum()/h[origins].sum())
                reference.append(values)
            exact_error=float(np.max(np.abs(curves-reference)))
            assert exact_error < 1e-12
            pooled=(curves*denominator[:,None]).sum(axis=0)/denominator.sum()
            # Cluster (independent realization) delta-method standard error of pooled ratio.
            residual=denominator[:,None]*(curves-pooled)
            se=residual.std(axis=0,ddof=1)/np.sqrt(len(states))/denominator.mean()
            assert np.all(np.abs(pooled-expected) <= 5*se+1e-12)
            results.append(dict(kind=kind,origin_spacing_frames=spacing,lag_spacing_frames=lag_spacing,
                n_frames=400,max_lag=100,replicas=300,p=p.tolist(),tau_frames=tau.tolist(),
                lags=lags.tolist(),analytic=expected.tolist(),pooled_acf=pooled.tolist(),
                pooled_standard_error=se.tolist(),mean_per_realization=curves.mean(axis=0).tolist(),
                max_matrix_reference_error=exact_error))
        print('Verified both ACF conventions, origin spacing',spacing,flush=True)
    return results


def main():
    result=dict(seed_acf=20261204,acf_checks=acf_checks(),
                origin_reference='independently constructed range, with final origin appended; no application sampling helper imported',
                numpy_version=np.__version__,python_version=sys.version)
    Path(__file__).with_name('markov_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print('All six ACF/sampling configurations passed',flush=True)

if __name__=='__main__': main()
