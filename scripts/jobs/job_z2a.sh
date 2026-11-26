#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -J znC_z2a
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=04:00:00
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
R=/arf/scratch/nparan/SilenitZn/01_yakinsama
for n in X1_e080k112 X2_e080k112 S60_e080k112 X1_e090k112 X2_e090k112 X1_e100k112 X2_e100k112 ZnO_e060 ZnO_e080 ZnO_e090 ZnO_e100 ZnO_e120; do
  [ -s $R/$n/run.in ] || continue
  grep -q 'JOB DONE' $R/$n/run.out 2>/dev/null && continue
  np=2; case $n in ZnO*) np=4;; esac
  ( cd $R/$n && { mpirun pw.x -npool $np -in run.in > run.out || mpirun pw.x -npool 1 -in run.in > run.out; } )
  grep -q 'JOB DONE' $R/$n/run.out && rm -rf $R/$n/out/*.save/wfc* $R/$n/out/*.wfc*
done
