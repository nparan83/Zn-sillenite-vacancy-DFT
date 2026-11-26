#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=12:00:00
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
cd /arf/scratch/nparan/SilenitZn/04_elek/$1 || exit 1
ok(){ grep -q 'JOB DONE' $1 && ! grep -qE 'convergence NOT achieved|Error in routine' $1; }
mpirun pw.x -npool 2 -in paw.in > paw.out 2>&1 && ok paw.out && mpirun projwfc.x -in proj.in > proj.out 2>&1
ok paw.out && ok proj.out && rm -f out/paw_$1.save/wfc* out/paw_$1.wfc*        # temizlik: yalniz basariyla bitince, yalniz wfc
mpirun pw.x -npool 2 -in nc.in > nc.out 2>&1 && ok nc.out && mpirun pp.x -in elf.in > elf.out 2>&1
ok nc.out && ok elf.out && rm -f out/nc_$1.save/wfc* out/nc_$1.wfc* elf.dat
echo "JD paw $(grep -c 'JOB DONE' paw.out) proj $(grep -c 'JOB DONE' proj.out) nc $(grep -c 'JOB DONE' nc.out) elf $(grep -c 'JOB DONE' elf.out)"
