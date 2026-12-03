#!/bin/bash
#SBATCH --export=ALL
#SBATCH -o 21_step_equilibration_gromacs.output.%j
#SBATCH -e 21_step_equilibration_gromacs.error.%j
#SBATCH -J 1180c166f2e323e3e0efb9efd5931fbe_21step
#SBATCH --time=48:00:00
#SBATCH --mem=64G
#SBATCH --nodes=1
#SBATCH --ntasks=32

flight start
flight env activate gridware

module load apps/gromacs_cuda/2026.1
module load apps/lammps/20230802/gcc-11.4.1+fftw3_double-3.3.10+openblas-0.3.21+openmpi-4.1.5+python3-3.10.5+ffmpeg-6.0.0

WORKDIR="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "${WORKDIR}"

set -euo pipefail

gmx_mpi grompp -f minimize_21step_gromacs.mdp -c anisocompression_gromacs.gro -p topol_gromacs.top -o minimize_21step_gromacs.tpr -r anisocompression_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm minimize_21step_gromacs -pin on

gmx_mpi grompp -f eq_step_00_gromacs.mdp -c minimize_21step_gromacs.gro -p topol_gromacs.top -o eq_step_01_gromacs.tpr -r minimize_21step_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_01_gromacs -pin on

gmx_mpi grompp -f eq_step_01_gromacs.mdp -c eq_step_01_gromacs.gro -p topol_gromacs.top -o eq_step_02_gromacs.tpr -r eq_step_01_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_02_gromacs -pin on

gmx_mpi grompp -f eq_step_02_gromacs.mdp -c eq_step_02_gromacs.gro -p topol_gromacs.top -o eq_step_03_gromacs.tpr -r eq_step_02_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_03_gromacs -pin on

gmx_mpi grompp -f eq_step_03_gromacs.mdp -c eq_step_03_gromacs.gro -p topol_gromacs.top -o eq_step_04_gromacs.tpr -r eq_step_03_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_04_gromacs -pin on

gmx_mpi grompp -f eq_step_04_gromacs.mdp -c eq_step_04_gromacs.gro -p topol_gromacs.top -o eq_step_05_gromacs.tpr -r eq_step_04_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_05_gromacs -pin on

gmx_mpi grompp -f eq_step_05_gromacs.mdp -c eq_step_05_gromacs.gro -p topol_gromacs.top -o eq_step_06_gromacs.tpr -r eq_step_05_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_06_gromacs -pin on

gmx_mpi grompp -f eq_step_06_gromacs.mdp -c eq_step_06_gromacs.gro -p topol_gromacs.top -o eq_step_07_gromacs.tpr -r eq_step_06_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_07_gromacs -pin on

gmx_mpi grompp -f eq_step_07_gromacs.mdp -c eq_step_07_gromacs.gro -p topol_gromacs.top -o eq_step_08_gromacs.tpr -r eq_step_07_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_08_gromacs -pin on

gmx_mpi grompp -f eq_step_08_gromacs.mdp -c eq_step_08_gromacs.gro -p topol_gromacs.top -o eq_step_09_gromacs.tpr -r eq_step_08_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_09_gromacs -pin on

gmx_mpi grompp -f eq_step_09_gromacs.mdp -c eq_step_09_gromacs.gro -p topol_gromacs.top -o eq_step_10_gromacs.tpr -r eq_step_09_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_10_gromacs -pin on

gmx_mpi grompp -f eq_step_10_gromacs.mdp -c eq_step_10_gromacs.gro -p topol_gromacs.top -o eq_step_11_gromacs.tpr -r eq_step_10_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_11_gromacs -pin on

gmx_mpi grompp -f eq_step_11_gromacs.mdp -c eq_step_11_gromacs.gro -p topol_gromacs.top -o eq_step_12_gromacs.tpr -r eq_step_11_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_12_gromacs -pin on

gmx_mpi grompp -f eq_step_12_gromacs.mdp -c eq_step_12_gromacs.gro -p topol_gromacs.top -o eq_step_13_gromacs.tpr -r eq_step_12_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_13_gromacs -pin on

gmx_mpi grompp -f eq_step_13_gromacs.mdp -c eq_step_13_gromacs.gro -p topol_gromacs.top -o eq_step_14_gromacs.tpr -r eq_step_13_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_14_gromacs -pin on

gmx_mpi grompp -f eq_step_14_gromacs.mdp -c eq_step_14_gromacs.gro -p topol_gromacs.top -o eq_step_15_gromacs.tpr -r eq_step_14_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_15_gromacs -pin on

gmx_mpi grompp -f eq_step_15_gromacs.mdp -c eq_step_15_gromacs.gro -p topol_gromacs.top -o eq_step_16_gromacs.tpr -r eq_step_15_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_16_gromacs -pin on

gmx_mpi grompp -f eq_step_16_gromacs.mdp -c eq_step_16_gromacs.gro -p topol_gromacs.top -o eq_step_17_gromacs.tpr -r eq_step_16_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_17_gromacs -pin on

gmx_mpi grompp -f eq_step_17_gromacs.mdp -c eq_step_17_gromacs.gro -p topol_gromacs.top -o eq_step_18_gromacs.tpr -r eq_step_17_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_18_gromacs -pin on

gmx_mpi grompp -f eq_step_18_gromacs.mdp -c eq_step_18_gromacs.gro -p topol_gromacs.top -o eq_step_19_gromacs.tpr -r eq_step_18_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_19_gromacs -pin on

gmx_mpi grompp -f eq_step_19_gromacs.mdp -c eq_step_19_gromacs.gro -p topol_gromacs.top -o eq_step_20_gromacs.tpr -r eq_step_19_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_20_gromacs -pin on

gmx_mpi grompp -f eq_step_20_gromacs.mdp -c eq_step_20_gromacs.gro -p topol_gromacs.top -o eq_step_21_gromacs.tpr -r eq_step_20_gromacs.gro -maxwarn 1
gmx_mpi mdrun -v -deffnm eq_step_21_gromacs -pin on

rm -f \#*
