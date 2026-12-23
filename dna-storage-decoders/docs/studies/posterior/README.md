> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

> These audited posterior measurements are included in the [combined local experiments](../posterior_suite/README.md). The newer runner shares the first round for the other two cohorts.

# Paired posterior feedback experiment

The original Figure 14 pilot matrix is fixed (seed 0, GF(256), N = 2048, M = 768, column weight two). Each operating point uses 100 fresh encoded blocks, with independent NumPy streams seeded by [481203, alpha times 100, block index]. Each block passes through the CH-1 simulator only once. Each of its 16 w41 inner words has 128 symbols and 100 reads. The AGP threshold is calibrated on a separate 48-word sample per scale with the existing study.setup routine.

The optimized decoders run separately on identical reads with fresh caches. Their order is balanced across blocks. Each worker warms up both inner methods. All decoders start uniformly, run at most 20 rounds of at most 20 LDPC iterations each, and stop at zero syndrome. A block fails if any decoded symbol differs from the transmitted codeword.

Each posterior is proportional to the product of the LDPC extrinsic probabilities and current inner likelihood, with the same 1e-12 likelihood floor as the optimized decoder. Full APP and AGP pass the normalized posterior directly. D-APP and D-AGP pass its normalized geometric mean with the last feedback distribution, initially uniform (weight 0.5).

Seconds measure elapsed time for each decoder call, including online preparation, pruning, APP, LDPC, validation, posterior updates, retries and failures. Encoding, channel simulation and offline calibration are excluded. Five worker processes run different blocks concurrently. The summed decoder times are not the elapsed duration of the parallel job. Compare timings within this run.

The per-scale intervals in summary.csv are exact pointwise binomial intervals. Overall results give equal weight to the four error scales. In paired.csv a rescue is a baseline failure that the alternative decoded correctly. A loss is the reverse. McNemar p-values are two-sided exact paired tests without multiplicity adjustment. Speedup is baseline total time divided by alternative total time. Its interval uses 5,000 paired bootstrap resamples stratified by error scale.

The paper points come from ../fig14/paper.csv, digitized from Figure 14 and checked against Figure 13. The authors used 100 errors per operating point. Our fixed sample of 100 blocks per point has lower precision. Agreement of a published point with a local interval does not show equivalence.

## Run from the project root on Apple silicon

Use Python 3.12 with NumPy and Pillow, macOS Arial fonts and Apple command line tools. The driver resumes from blocks.csv. Use a fresh copy without that CSV for an independent rerun of the same seeds.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
sh build.sh
python3 posterior_run.py
python3 posterior/stats.py
python3 posterior/plot.py
```
