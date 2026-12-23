> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Iterative GD-64 and AGP

From this folder run the following with Python 3.12, NumPy, SciPy, pandas and Matplotlib.

    python -B run.py
    python -B analyze.py
    python -B plot.py

The driver skips complete JSON files. To replay, copy the Python files and restart directory into a fresh folder. The cache is generated on demand. raw contains the current matched runs. restart contains the previous full-restart reference for verification. The analysis checks all first-round error counts, parity outcomes and iterations against that reference, and checks every full APP round. It checks that decoder identities stay fixed. Each block was processed sequentially by three methods in rotated and reversed orders with four worker processes, one numerical thread per worker. Timings vary with load.

## Protocol

Same seeds as the previous BLER pilot, six independent blocks at each CH-1 alpha, depth 100, original 256-recipe w41 alphabet. GF(256) code of length 2048, dimension 1280, column weight 2, code seed 1. Sixteen inner words of length 128 per block. Up to 20 FFT-SPA iterations per round and four rounds. A satisfied syndrome stops decoding. Final BLER uses exact equality with transmitted symbols. No method switches to another one. Full APP uses the LDPC extrinsic distribution directly.

For GD-64, sum the four extrinsic probabilities per group modulo 64 before each new drift recursion. Hold each group representative fixed at its uniform recipe average. Compute all 256 outgoing likelihoods. For AGP, cache the original approximate geometry distribution q from the independent threshold calibration and the current reads. At each retry rank all 256 by normalized q times the latest LDPC extrinsic probability. Apply the same score cutoff as in round one, retaining at least one candidate. Previously excluded symbols can return. Use the restricted, renormalized LDPC prior for drift. The outgoing likelihoods exclude the local prior and allocate 1% total mass uniformly to discarded candidates if present. The 3% training exclusion target was calibrated for the first round only.

## Measurements

blocks.csv has the time summed over all rounds, first-pass results and exact final outcome. rounds.csv reports K, LDPC iterations, residual symbol errors and stage times. K counts drift hypotheses. summary.csv includes exact pointwise 95% binomial intervals, counts of newly lost and gained blocks relative to full APP, and successful payload bits per second. All means include failures. Pooled results equally weight six distinct noise settings. Time includes online preparation, APP and LDPC. It excludes synthesis, calibration, setup, logging and external validation.

For comparison, prior_errors is from the earlier fallback run on these same reads. restart_s reconstructs the former timing using the new first round plus up to three current full rounds after failed parity. This is a counterfactual accounting estimate. All iterative times are freshly measured. The old_seconds column gives the historical times separately. With six pairs at each scale, differences are descriptive only.
