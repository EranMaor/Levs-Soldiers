# Original experiment code

The scripts were collected from two execution environments. [experiments](experiments/) contains the drivers, analysis, plotting, checks and shared models. [optimized](optimized/) contains the corresponding vectorized APP routines, kernels, bindings and specialized builders. [history/app_calc.py](history/app_calc.py) is the pre-vectorization reference.

The original scripts import neighboring files and resolve data relative to their locations. The preparation command copies them into a new working directory, restores the recorded paths and checks SHA-256 hashes. Run simulations and analysis there. Files under `results` remain unchanged.

## Restore the studies

Run these commands at the repository root. The destination must be new.

```sh
python tools/prepare.py --check
python tools/prepare.py
```

This creates `work/` with code, inputs, measurements, notes and unpacked checkpoints. The default omits compiled libraries. Use `--out work-other` to select a different directory or `--fresh` for sources and cached LDPC matrices alone. Use the restored data for analyses and for studies that depend on earlier controls.

## Apple silicon

The recorded environment used Python 3.12.16, NumPy 2.3.5, Apple Clang and Accelerate. Install [local dependencies](experiments/requirements-macos.txt) in a dedicated environment. For a native replay use the bundled macOS arm64 libraries in a new copy. The public copy uses relocatable install names for the 12 depth-specific libraries. Their machine instructions were checked against the originals. The archived protocols retain the original checksums. With --prebuilt, the restored working copies of the protocols reference the packaged binaries instead.

```sh
python tools/prepare.py --prebuilt --out work-mac
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python tools/check_native.py work-mac
cd work-mac
python verify.py
python -m fig14_all.check_depths
python paper/ieee/verify.py
```

For a source build start in a fresh directory. The native code depends on the specified dimensions and CPU features. Use the supplied packers with assertions enabled.

```sh
python tools/prepare.py --fresh --out work-new
cd work-new
sh build.sh
python -m fig14_all.build
python -m depth_curve.build
```

The last build is needed only for the exploratory depths. A fresh four-method Figure 14 run requires the preceding posterior blocks in this order. These commands can take hours.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python posterior_run.py
python -m posterior_waterfall.run
python -m posterior_waterfall.analyze
python -m fig14_all.low
python -m fig14_all.run
python -m fig14_all.analyze
python -m fig14_all.verify
```

Use `python -m fig14_all.plot` and `python -m fig14_all.explore` to regenerate figures. The plots expect macOS fonts. The saved reference CSVs are sufficient for comparison. Optional extraction scripts expect a separate local copy of the article.

| Study | Driver or notes |
|---|---|
| Four matched receivers, independent timer | [posterior_run.py](experiments/posterior_run.py) |
| Shared first round and feedback update | [posterior_suite/run.py](experiments/posterior_suite/run.py) |
| Geometry, channel and calibration | [experiment.py](experiments/experiment.py), [tune.py](experiments/tune.py), [study.py](experiments/study.py) |
| Native kernels | [kernels.cpp](optimized/kernels.cpp), [fast.py](optimized/fast.py), [depth adapter](optimized/fig14_all/depth.py) |
| Historical extrinsic controls | [legacy drivers](experiments/audit/legacy/), [instructions](../docs/studies/audit/legacy/README.md) |
| Correctness and feedback | [audit](experiments/audit/), [replay](experiments/feedback_replay.py) |
| Cutoff studies | [50 reads](../docs/studies/pruning50/README.md), [60–100 reads](../docs/studies/cutoff_depth/README.md), [unfinished extension](experiments/depth_curve/) |
| Paper tables | [collection](experiments/paper/collect_ieee.py), [analysis](experiments/paper/ieee/analyze.py), [verification](experiments/paper/ieee/verify.py) |

The original protocols include hashes of inputs, interpreter versions and binaries. A different build can change the last digits and some iterative trajectories. Keep new checkpoints in a separate run directory. The original audit manifest covers the earlier driver revisions now preserved under `audit/legacy`.

## Linux and earlier studies

Each [remote study](experiments/remote/) has its own versions of the modules. From the repository root the following rebuilds the main remote analysis in a restored copy. Use a separate Python 3.12 environment with the [remote requirements](experiments/remote/waterfall/requirements.txt).

```sh
python tools/prepare.py --out work-linux
cd work-linux/remote/waterfall
python -m pip install -r requirements.txt
python analyze.py
python figures.py
```

Reanalysis reads the saved JSONs. The [native simulation](optimized/remote/waterfall/) requires Linux x86-64, AVX-512, libmvec and a C++17 compiler. See the [original instructions](../docs/studies/remote/waterfall/README.md) for building and running `sweep.py`. The remote studies build their own matrix cache from seed 1 when required. Check each study's README before running a driver as some rewrite their original CSVs.

The [layout manifest](../tools/layout.csv) maps each historical path to its repository file or ZIP member, byte length and SHA-256. The notes under [docs/studies](../docs/studies/) have updated links. Restored copies retain the historical layout. Private chat identifiers were removed.
