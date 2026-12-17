#!/bin/bash
# 0262 benchmark of the RI-RS D(q) grid-point cut: all five runs of each crystal given as argument, one after the other, on one node.
# usage: sbatch -N 1 run_bench.sbatch <crystal> [<crystal> ...]
#SBATCH --ntasks-per-node=8 --cpus-per-task=16 --exclusive --no-requeue
module load DefaultModules toolchain/foss/2025b >/dev/null 2>&1
D=${BENCH_DIR:?set BENCH_DIR to the folder holding crystals/ and runtime_<binary>/}
export CP2K_DATA_DIR=$D/data OMP_NUM_THREADS=16 OMP_PLACES=cores OMP_PROC_BIND=close OPENBLAS_NUM_THREADS=1 OMP_STACKSIZE=256M
LI=${LIBINT_LIB:?set LIBINT_LIB to the libint library folder}
ulimit -s unlimited
# Arguments: crystal folders under crystals/, run one after another.
for crystal in "$@"; do
B=$D/crystals/$crystal
for run in ref fix_e8 fix_e14 master_e8 master_e14; do
  cd $B/$run || continue 2
  b=$(cat binary)
  LD_LIBRARY_PATH=$D/runtime_$b:$LI:$LD_LIBRARY_PATH srun -c $SLURM_CPUS_PER_TASK --cpu-bind=cores \
    $D/runtime_$b/cp2k.psmp -i run.inp -o run.out > run.log 2>&1
  echo "$run exit $? $(date +%H:%M:%S)" >> $B/progress.log
  if [ $run = ref ] && ! ls *-RI_RS_RPA.restart >/dev/null 2>&1; then
    echo "ref wrote no restart" >> $B/progress.log; continue 2
  fi
done
done
exit 0
