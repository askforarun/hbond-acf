#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
GMX_BIN=${GMX_BIN:-/opt/gridware/depots/761a7df9/el9/pkg/apps/gromacs_cuda/2026.1/gcc-11.5.0+python3-3.10.5+openmpi-5.0.9+fftw3_float-3.3.10+nvidia-cuda-12.3.2+openblas-0.3.21/bin/gmx}
mkdir -p output
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
previous=build/system/structure.gro
for stage in minimize eq_{01..21} npt_600K production_600K_300ps_0p004ps; do
 prefix=output/$stage
 if [[ -f $prefix.gro ]] && grep -q 'Finished mdrun' "$prefix.log"; then previous=$prefix.gro; continue; fi
 if [[ ! -f $prefix.tpr ]]; then
  flags=()
  if [[ $stage == production_600K_300ps_0p004ps ]]; then flags=(-t output/npt_600K.cpt); fi
  "$GMX_BIN" grompp -f mdp/$stage.mdp -c "$previous" -p build/system/system.top -o "$prefix.tpr" -po "$prefix.mdout.mdp" "${flags[@]}"
 fi
 restart=()
 if [[ -f $prefix.cpt ]]; then restart=(-cpi "$prefix.cpt" -append); fi
 "$GMX_BIN" mdrun -s "$prefix.tpr" -deffnm "$prefix" -ntmpi 1 -ntomp "$OMP_NUM_THREADS" -pin on -nb cpu -pme cpu -bonded cpu -update cpu "${restart[@]}"
 previous=$prefix.gro
done
