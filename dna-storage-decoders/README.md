# Composite-symbol decoding with APP, D-APP, AGP and D-AGP

Start with the [readable Python walkthrough](readable/README.md) or open the [four-method comparison](results/figures/fig14_all/explore.html) locally. The [comparison table](results/tables/comparison.csv) gives block error rate (BLER), decoder seconds and seconds per block for each method and operating point.

| Receiver | Symbols passed to APP | Prior on the next round | Complete Python loop |
|---|---|---|---|
| Full APP | All 256 | LDPC feedback | [app.py](readable/decoders/app.py) |
| D-APP | All 256 | Damped feedback | [dapp.py](readable/decoders/dapp.py) |
| AGP | Candidates selected by adaptive geometric pruning | LDPC feedback | [agp.py](readable/decoders/agp.py) |
| D-AGP | Same selection rule as AGP | Damped feedback | [dagp.py](readable/decoders/dagp.py) |

## Run a small example

Use Python 3.12 from this directory. The readable implementation needs only NumPy.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m readable.demo
python -m unittest discover -s tests
```

The demo generates one small codeword, transmits it once and gives the same reads to all four methods. It reports parity, actual symbol errors, rounds and elapsed time. The example uses 16 symbols so the loops are easy to trace. Use the archived study tables for measured performance at 2,048 symbols.

## Repository map

| Folder | What to open |
|---|---|
| [readable](readable/README.md) | The simulator, encoder, APP, pruning, feedback, FFT LDPC and four receiver loops |
| [code/experiments](code/experiments/) | Original drivers, calibration, timing, analysis, audit and plotting code |
| [code/optimized](code/optimized/) | Vectorized NumPy, native C++ and Python bindings for Apple silicon and Linux |
| [code/history](code/history/) | [Original loop-based APP](code/history/app_calc.py) before vectorization |
| [results](results/README.md) | [Figures](results/figures/), [data tables](results/tables/), [checkpoints](results/checkpoints/), input matrices and run protocols |
| [docs](docs/studies/README.md) | Study notes, [IEEE-style paper](docs/papers/output/pdf/D-AGP-IEEE.pdf) and [manual](docs/papers/D-AGP-manual.pdf) |
| [tools](tools/) | Verify the archive, rebuild the comparison and restore the [experiment layout](code/README.md) |

## Which results answer which question?

The **local posterior study** compares all four methods on 5,900 matched blocks across 59 conditions. The **remote extrinsic study** compares Full APP, D-APP and D-AGP on 1,400 matched blocks at 100 reads. Its historical label `AGP` means **D-AGP**. The comparison CSV uses the expanded names and keeps both studies separate. Compare timings within each study and condition.

- [Figure 14 grid and extensions](results/figures/output/pdf/figure14-posterior.pdf) · [23,600 local method outcomes](results/tables/fig14_all/blocks.csv)
- [Remote waterfall](results/figures/remote/waterfall/results/waterfall.pdf) · [4,200 remote method outcomes](results/tables/remote/waterfall/results/blocks.csv)
- [Posterior vs. extrinsic replay](results/tables/fig14/feedback/summary.csv) · [All earlier pilots and pruning studies](results/README.md)

```sh
python tools/prepare.py --check
python tools/verify_results.py
```

These checks read the saved files without running simulations. See [experiment instructions](code/README.md) for the native decoders and platform requirements.
