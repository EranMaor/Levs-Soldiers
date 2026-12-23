> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Feedback replay for the Figure 14 pilot

The benchmark reuses the seed-zero local matrix and the exact [0, alpha times 100, block index] random streams in figure14_run.py. Each pair shares its original observation and first APP and LDPC pass. Both arms use all 256 candidates, fresh LDPC initialization per round, no damping, and up to 20 rounds of 20 iterations. A recovery requires exact equality to the transmitted 2,048 symbols.

The extrinsic arm returns the normalized product of the check messages. The posterior arm multiplies that product by the current APP likelihood with the same 1e-12 floor as kernels.cpp, then normalizes each row. It verifies the resulting maximum-probability symbol equals the LDPC decoder hard decision for every feedback update. The original driver, decoder and trial CSV are unchanged.

paired.csv contains the 51 failures and 31 successes that reached round two. The path fields list residual symbol counts at each round. summary.py checks the original extrinsic residuals, parity flags, round counts and iteration totals before combining the replay results with the 418 first-round successes that needed no feedback. The intervals are pointwise two-sided 95% Clopper–Pearson intervals for the 100 trials per scale. They are descriptive because this diagnostic was selected after observing the pilot.

Run from the project root with the environment described in fig14/README.md. The replay resumes existing pairs by block ID.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 feedback_replay.py
python3 fig14/feedback/summary.py
```
