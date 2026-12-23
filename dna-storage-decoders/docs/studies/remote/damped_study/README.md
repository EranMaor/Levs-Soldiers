> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Damped AGP study

## Questions and design

Does damping help all three iterative receivers? Does AGP still reduce total time when the full decoder receives the same damping? Does the original 0/36 result persist on new data? The primary comparison is D-AGP with damped full APP. The feedback weight was frozen at 0.5 for all fresh tests. No parameter was changed after seeing the fresh outcomes.

* **matched** uses 12 new blocks in each of six error-scale cells. Each of the 72 blocks is decoded by full APP, GD-64 and AGP both with and without damping. Within each family, both variants have identical round one and are charged its measured time. The order of the three families is balanced and the two paths follow a seeded random order.
* **sweep** replays six earlier blocks at each scale. All four AGP weights (0.25, 0.5, 0.75, 1) share the same first attempt. The old pilot influenced method development. Do not pool its results with new data. previous.csv is the saved pilot trace used to check exact reproduction of the undamped and half-weight results.
* **extra** measures D-AGP only on 18 more fresh blocks per scale. **validation** comprises these 108 plus the 72 matched D-AGP blocks. It assesses absolute D-AGP reliability. Use only the matched group to estimate relative speed or failure differences.

## Reproduction

Run in this directory using Python 3.12 with the versions in requirements.txt. The 4-worker execution uses one numerical thread per worker. The driver saves an atomic JSON per block. Existing JSON files are skipped. Use a new directory containing only the Python files and previous.csv to repeat from scratch.

    python -B checks.py
    python -B run.py
    python -B analyze.py
    python -B plot.py

The default counts define this release. For an unfinished run use analyze.py --progress only for monitoring. The plot and final validation checks assume the default counts. A different study needs a new results folder. Timing depends on hardware, worker load and the implementation. environment.txt records the local CPU and numerical stack.

## Channel and receiver

CH-1 bounded insertion by duplication, deletion and substitution, 100 reads, original w41 256 symbols. Error scale multiplies the three error probabilities. The one fixed GF(256) LDPC code has length 2048, dimension 1280, variable degree two and seed 1. Sixteen inner words of 128 symbols make up a codeword. A zero syndrome ends decoding. Each round permits 20 FFT-SPA iterations, up to four rounds per block. All methods keep their original inner decoder. No uniform restart or full fallback. Success requires equality of all 2048 symbols with the transmitted codeword.

On each retry, multiply the previous smoothed prior to power (1 − λ) by the latest extrinsic probabilities to power λ, then normalize. The initial prior is uniform. λ=1 uses the latest extrinsic feedback alone. GD-64 sums this prior into 64 groups for drift and evaluates 256 output recipes. AGP uses cached geometric scores times the smoothed prior to rebuild its support. Drift uses the prior restricted to that set. AGP retains a uniform 1% total tail whenever symbols are omitted. Each cell's original threshold is calibrated on 48 independent words at a nominal 3% first-pass exclusion rate. Later-round exclusion is measured, not constrained. No transmitted information enters receiver decisions.

## Files and uncertainty

* raw records simulator seeds, AGP threshold, per-round exact errors, parity, active candidates, iterations and time. The disjoint random streams use 8937221 for fresh units, 2849135 for historical units, and 70311 for calibration.
* results/blocks.csv contains per-method results. results/rounds.csv contains per-attempt diagnostics. The field rate_s1 uses the transmitted symbol's outgoing probability floored at 1e−12. It is a diagnostic, not a channel capacity estimate.
* results/summary.csv gives per-scale and pooled means. BLER counts all incorrect blocks including undetected errors. The 95% Clopper–Pearson limits are pointwise by scale. No common binomial rate is assumed across the pooled heterogeneous conditions. Goodput is 10,240 times the number of correct blocks divided by total measured seconds.
* results/paired.csv compares D-AGP with each baseline. Gained means only D-AGP succeeds. Lost means only the baseline succeeds. Speedup is summed baseline seconds over summed D-AGP seconds, with 5,000 paired bootstrap draws stratified by error scale. The exact two-sided sign test on discordant pairs is descriptive and unadjusted for multiple comparisons. Nonsignificance cannot establish equivalent BLER.
* Seconds include online preprocessing, damping, APP and LDPC through success or failure. Offline threshold fitting, channel and code construction, generation, truth checks and file output are excluded. The matched decoder timings assign the full common first-round cost to each variant. D-AGP's validation timings also include the separate extra run and should not be compared directly with unmatched baselines.

The results apply to the specified simulated channel, code, depth and four-round budget. These measurements do not resolve the very low BLER region or reproduce the paper's 20-round stopping protocol.
