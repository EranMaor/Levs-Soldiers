> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# GD-64 with adaptive geometric output pruning

Run in this directory using Python, NumPy and pandas. Existing measurements are in blocks.csv and summary.csv. Rerunning replaces them.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -B check.py
    python -B run.py
    python -B summarize.py

CH-1 at 100 reads, original w41 alphabet. Each of four fresh blocks per alpha has 2,048 GF(256) symbols in 16 words. The code has 1,280 information symbols, degree two and seed 1. Each method sees identical reads, with method order rotated across blocks. No true alignment enters decoding.

| Method | Forward and backward recursions | Output recipes |
|---|---|---|
| full | All 256 | All 256 |
| gd | 64 fixed recipe averages | All 256 |
| agp | Geometric shortlist | Same shortlist |
| hybrid | 64 fixed recipe averages | Geometric shortlist |

GD averages over the lightest w41 layer. The hybrid leaves all drift groups active even when the shortlist omits every member of a group. check.py compares its sparse projection with dense GD scores masked and renormalized before the LDPC tail is added.

The geometric settings in chosen.csv were frozen from the earlier independent calibration. Optional tune.py reproduces that search using training words with a 3% exclusion target. Both shortlist methods reserve 1% total mass uniformly for discarded symbols when any are omitted. The shortlist is computed once per position and uses observations and channel parameters only.

LDPC has up to 20 iterations per round. After a failed syndrome, all approximate methods restart with the original full decoder and uniform priors. Further full rounds use feedback. Four rounds maximum. Equality with the transmitted codeword determines final success. Recovered exclusions are counted after the first LDPC attempt. Mean K refers to the output.

Time includes online preprocessing, APP, LDPC and retries. It excludes encoding, simulation, offline tables, tuning and external validation. Timings are single measurements per block, with no guarantee of equal machine load. Speedups use ratios of summed times. The pilot is too small for BLER estimates.
