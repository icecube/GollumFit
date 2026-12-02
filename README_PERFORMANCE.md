# Fast likelihood

The likelihood and its 38-parameter gradient are about 25 times faster per evaluation than with
the original weighter chain, and give the same result to float rounding.

## What changed

- **Reduced splines** (`include/ReducedSplines.h`, `include/SystematicsCache.h`). The DOM-efficiency,
  hole-ice and attenuation corrections are 3-D tensor-product B-splines in (log10 E, cos zenith,
  nuisance parameter). An event's energy and zenith never change during a fit, so the sums over
  the first two axes are done once per event, leaving a short 1-D spline in the nuisance parameter. Each evaluation then costs a 1-D spline
  instead of a 3-D one.
- **Closed-form gradient** (`include/FastWeighter.h`). The event weight and its 38 partial
  derivatives are written out directly instead of being computed with 38-component dual numbers.
- `WeighterMaker` (`include/analysisWeighting.h`) returns these fast weighters. The original chain
  is kept as `LegacyWeighter`; `GollumFit::CheckFastWeighter(params)` (also in Python) evaluates
  every event with both and returns the largest relative difference.
- **Likelihood engine** (PhysTools, `vendor/PhysTools` at `ced3adf`, merged into PhysTools master):
  the thread pool is kept between evaluations, observation and simulation bins are paired once,
  and the likelihood is no longer printed on every evaluation. PhysTools is compiled into
  GollumFit, so run `make clean` after updating it.
- Smaller fixes: event containers are `std::vector` (the fast weighters index events by address),
  `SetData` resets the likelihood problem, `FitResult` counters are initialised, the compact file
  is read in one block, and the heavy Python calls release the GIL.
- Build: `-O3 -g -DNDEBUG -fno-math-errno` by default, portable to any CPU. `./configure
  --with-march=haswell` (or `native`) adds `-march`, which `python/setup.py` picks up too; it is
  about 20 % faster on one thread.

## Performance and accuracy

Example fit in `examples/fitting_to_null` (334,683 FastMC events, 38 free parameters), one Xeon
Platinum 8480CL node, original build vs this branch:

| | 1 thread | 8 threads |
|---|---|---|
| whole fit | 58 min → 1 min 51 s (31x) | 7 min 40 s → 15.5 s (30x) |
| one fit evaluation (value + gradient) | 3.23 s → 0.124 s (26x) | 0.430 s → 0.018 s (24x) |
| one value-only evaluation | 1.06 s → 0.045 s (23x) | 0.131 s → 0.007 s (18x) |

Bin expectations agree with the original code within 2.5e-6 (relative), -ln L within 2e-3, and
the best-fit parameters well within their prior widths; an injection-recovery test with randomly
drawn nuisance parameters gives the same fits with both builds. `tests/test_gollumfit.py` passes.
The per-event table costs about 550 bytes per simulated event (about 0.5 GB for 1 M events);
worker processes forked from one prepared `GollumFit` object share it.

## Which spline tables are supported

Any 3-D tables of the same kind work unchanged: log10 E and cos zenith on the first two axes, the
nuisance parameter on the last, any knots and grid size, spline order up to 7, up to 256
coefficients on the parameter axis. Tables of another shape (for example 4-D with inelasticity,
or a spline in two nuisance parameters), different event coordinates or nominal values, and any
change to the weight formula need code changes, since the gradient is written by hand.
Unsupported tables are rejected with an error rather than giving wrong numbers.

## Checking a build

In `examples/fitting_to_null`, with the original build's environment and then this branch's:

```
python bench_llh.py --no-fit --out bench_original.npz     # original build
python bench_llh.py --no-fit --out bench_fast.npz         # this branch
python bench_compare.py bench_original.npz bench_fast.npz  # bins, -ln L at five parameter points
python check_fast_weighter.py                              # fast vs original weighter, every event
```

`bench_common.py` holds the example's configuration (spline paths, binning, priors, test points).
Run `bench_llh.py` with `--threads 2` or more as well as 1.
