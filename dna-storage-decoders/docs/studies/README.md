> These are the original study notes. Run commands in the [restored experiment directory](../../code/README.md).

# Local decoder experiments on Apple silicon

The [higher-depth cutoff study](cutoff_depth/README.md) evaluates separate first-round and retry percentiles at 60, 70, 80, 90 and 100 reads. It includes a [comparison on 1,160 fresh blocks](../../results/figures/cutoff_depth/comparison.png), [six policies](../../results/figures/cutoff_depth/policies.png) and an [opt-in decoder](../../code/experiments/cutoff_depth/policy.py).

The [50-read D-AGP pruning study](pruning50/README.md) compares eight policies on the same 800 blocks and checks depth-dependent cutoffs at 60, 70 and 100 reads. See the [BLER and runtime comparison](../../results/figures/pruning50/pruning.png) and [results by error scale](../../results/figures/pruning50/scales.png).

The [four-decoder Figure 14 comparison](fig14_all/README.md) covers all 46 published points, with 100 matched blocks each across six read depths. See the [vector figures](../../results/figures/output/pdf/figure14-posterior.pdf), [interactive comparison](../../results/figures/fig14_all/explore.html) and [extended 100-read measurements](../../results/tables/fig14_all/r100.csv).

The [completed posterior waterfall](posterior_waterfall/README.md) includes 700 independently timed matched blocks over α = 1.05–1.35. Its [chart](../../results/figures/posterior_waterfall/waterfall.png) and [summary](../../results/tables/posterior_waterfall/summary.csv) include the 300 additional blocks at α = 1.25, 1.30 and 1.35.

See the [paper readiness review](paper/README.md) for the completed 1,400-block extrinsic study from the original research thread, the separate local posterior results and the remaining experiments.

The active experiments use **LDPC posterior feedback** for Full APP, D-APP, AGP and D-AGP. See the [comparison chart](../../results/figures/posterior_suite/comparison.png), [BLER and runtime by error scale](../../results/tables/posterior_suite/summary.csv) and [methods and verification](posterior_suite/README.md). All four decoders use identical reads within each of the 948 local blocks.

## Run from the project root

Use the same interpreter as the saved run (arm64 Python 3.12.16 with NumPy 2.3.5). Plotting uses Pillow and the macOS Arial fonts. The native library uses Apple Clang and Accelerate. The current working copy already contains the compiled library and both cached LDPC matrices.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m posterior_suite.run
python3 -m posterior_suite.analyze
python3 -m posterior_suite.plot
```

The first command verifies existing checkpoints and fills any missing blocks in the low-error and Figure 14 experiments. It accepts `--workers 5` and `--design low` or `--design fig14`. The high-error experiment in [posterior/](posterior/README.md) already used posterior feedback. The analysis imports its verified rows, checks all three experiments and writes results under [posterior_suite/](posterior_suite/README.md).

The short entry points `python3 benchmark.py` and `python3 figure14_run.py 100` now run the corresponding fixed-size posterior cohorts. Use `python3 summarize.py` to regenerate the combined tables or `python3 fig14/compare.py` to regenerate both tables and plot. Optional regression checks are documented in the [experiment notes](posterior_suite/README.md).

For a clean rebuild, use a separate copy with a fresh `posterior_suite/raw/` directory and run `sh build.sh` before the commands above. The runner checks the interpreter, native library, sources and matrix hashes to prevent accidental mixing after changes. Preserve the original data files used by the analysis. A different binary or numerical environment can change individual trajectories.

## Historical data

The original root-level `blocks.csv` and `summary.csv` and the [initial Figure 14 run](fig14/README.md) remain extrinsic controls. Their original drivers and instructions are in [audit/legacy/](audit/legacy/README.md). The [correctness audit](audit/README.md) explains both feedback conventions, the native kernel checks and the limitations of comparisons to the published figure. Diagnostic scripts that compare feedback conventions still retain both arms.
