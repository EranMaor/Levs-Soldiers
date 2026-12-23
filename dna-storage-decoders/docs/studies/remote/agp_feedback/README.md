> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Iterative AGP retry policies

Run from this folder using Python 3.12, NumPy, SciPy and pandas.

    python -B run.py
    python -B analyze.py
    python -B plot.py

Plotting also uses Matplotlib. The driver resumes complete JSON files. Copy the Python files and reference.csv into a fresh directory for an independent run. The file reference.csv contains the previous iterative pilot. Analysis checks that each baseline round reproduces the original AGP residual symbol error and iteration counts. Timings are measured anew.

All policies use the same 36 blocks as the prior iterative AGP pilot. CH-1 with 100 reads, 16 inner words of length 128 per block, original w41 alphabet, GF(256) LDPC length 2048 and dimension 1280 with column weight 2 and code seed 1. Six independent blocks per error scale, each decoded by every policy. Each round stops at a zero syndrome or 20 LDPC iterations. A nonzero syndrome starts a new round until the four-round limit. No full APP fallback. BLER checks the whole transmitted codeword. The syndrome weight counts nonzero GF(256) checks, independent of ground truth.

Round one is unchanged. Later rounds use the same geometric estimate and 1% omitted probability reserve. The score cutoff is calibrated for 3% exclusion on 48 separate first-round training words per condition. The following policies are separate, untuned choices.

* agp ranks using the normalized product of cached geometric weights and latest LDPC extrinsic probabilities. It thresholds that score, always retaining the best symbol. It uses the normalized LDPC prior on the retained set for drift.
* min8 also keeps the eight highest ranked symbols on each retry, even below the cutoff.
* damped uses the normalized geometric mean of the previous smoothed prior and the new extrinsic probabilities for both selection and drift. Initialize with a uniform prior. This halves each new log probability ratio contribution.
* expand monitors syndrome weight at the end of every round. If the latest weight is nonzero and at least the preceding weight, the next round unions each affected position's current list with its original geometric shortlist. Affected means incident to a currently unsatisfied check. It can trigger in rounds 3 and 4 only. It keeps the LDPC prior and does not force a probability reset.

Timing includes online selection, APP, LDPC and all retries, even failures. Shared identical rounds are computed once and their elapsed times charged to every policy using them. Expansion also pays for syndrome monitoring. Distinct paths are timed separately in randomized method order. Four single-thread workers process different blocks. Offline calibration, simulation and truth diagnostics are excluded. Timing is sensitive to machine load. The cost of each trial is a sum of the timed stages.

raw contains the paired runs. rounds.csv records list sizes, violated checks, symbol errors, target positions, iterations and timing. blocks.csv aggregates all attempts. summary.csv reports BLER, mean seconds, payload goodput and paired changes. Gained and lost are measured relative to unchanged iterative AGP. The exploratory bootstrap resamples six matched blocks within each error scale 10,000 times. The pilot is too small to claim BLER equivalence or to optimize hyperparameters.
