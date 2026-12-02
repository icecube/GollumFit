#!/bin/bash
#SBATCH --job-name=gollum_march
#SBATCH --output=march_%j.out
#SBATCH --error=march_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=12000
#SBATCH --time=02:00:00
#SBATCH --partition=test
# Builds the perf worktree twice (portable default flags, then --with-march=haswell) into local_perf and
# runs the bin/likelihood regression and per-evaluation timing for each. Leaves the haswell build installed.
set -e
source /n/home01/awen/meows_home/GollumFit_test/GollumFit-perf/examples/setup.sh
export PYTHONNOUSERSITE=1
ROOT=/n/home01/awen/meows_home/GollumFit_test/GollumFit-perf
echo "host $(hostname) cpu: $(grep -m1 "model name" /proc/cpuinfo)"
for variant in portable haswell; do
  cd $ROOT
  if [ $variant = haswell ]; then MARCHOPT=--with-march=haswell; else MARCHOPT=; fi
  ./configure --prefix=$PREFIX --with-boost=$BOOST_DIR --with-nusquids=$PREFIX --with-leptonweighter=$PREFIX --with-squids=$PREFIX --with-phystools=$PREFIX $MARCHOPT > build_march_$variant.log 2>&1
  echo "=== $variant: $(grep -E "^ARCH_FLAGS=|^CXXFLAGS \+=" Makefile | tr "\n" " ")"
  make clean >> build_march_$variant.log 2>&1
  make -j8 >> build_march_$variant.log 2>&1 && make install >> build_march_$variant.log 2>&1
  cd python && rm -rf build dist *.egg-info && env -u PYTHONNOUSERSITE python setup.py install --prefix=$PREFIX > ../build_py_march_$variant.log 2>&1
  echo "python ext march flags: $(grep -o "\-march=[a-z0-9-]*" ../build_py_march_$variant.log | sort -u | tr "\n" " ")"
  cd $ROOT/examples/fitting_to_null
  echo "module $(python -c "import GollumFitPy; print(GollumFitPy.__file__)")"
  for t in 1 8; do
    python bench_llh.py --threads $t --no-fit --repeat 5 --out bench_march_${variant}_t$t.npz 2>&1 | grep "^\[bench\]"
    python bench_compare.py bench_reference.npz bench_march_${variant}_t$t.npz || true
  done
  python check_fast_weighter.py 2>&1 | grep "^\[check\] WORST"
done
python bench_compare.py bench_march_portable_t1.npz bench_march_haswell_t1.npz || true
