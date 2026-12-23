> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

# Posterior feedback on the existing local blocks

[Comparison chart](../../../results/figures/posterior_suite/comparison.png) · [Results by scale](../../../results/tables/posterior_suite/summary.csv) · [All method outcomes](../../../results/tables/posterior_suite/blocks.csv) · [Figure 14 data](../../../results/tables/posterior_suite/figure14.csv)

All four decoders ran on the same reads for each of 948 distinct blocks. The three experiments retain their existing error scales, seeds and sample sizes. No remote observations or duplicate replays are included.

## Results

Each entry gives **failed blocks / tested blocks** and **total decoder seconds**. Summed decoder times include failed attempts. Timing comparisons are meaningful within a row. The [summary](../../../results/tables/posterior_suite/summary.csv) also reports BLER, pointwise intervals by scale, mean and median times, iteration counts and undetected errors.

| Experiment | Full APP | D-APP | AGP | D-AGP |
|---|---:|---:|---:|---:|
| Low error | 0/48 · 25.17 s | 0/48 · 25.31 s | 0/48 · 16.98 s | 0/48 · 17.01 s |
| Figure 14 pilot | 0/500 · 379.07 s | 0/500 · 367.94 s | 4/500 · 322.55 s | 0/500 · 262.45 s |
| Higher error | 6/400 · 723.79 s | 3/400 · 620.53 s | 31/400 · 717.06 s | 1/400 · 377.50 s |

D-AGP used 31% less decoder time than Full APP in the Figure 14 pilot and 48% less in the higher-error experiment. In the latter, both failed on block 29 at α = 1.20. D-AGP recovered the other five Full APP failures. The observed BLER difference rests on those five blocks. A two-sided exact matched-pair test gives p = 0.0625 before any adjustment for multiple comparisons. This sample does not establish lower underlying BLER for D-AGP. Five AGP errors passed the syndrome check and still count as failures.

### Full APP compared with the paper

Only the two studies using the same seed-zero LDPC matrix contribute to the [Figure 14 comparison](../../../results/tables/posterior_suite/figure14.csv). Their trial streams differ, giving 200 blocks at α = 1.05 and 1.10 and 100 at every other point. The paper column comes from the [existing digitization](../../../results/tables/fig14/paper.csv) of [Kaneko and Shibata, Figure 14](https://doi.org/10.1109/ACCESS.2026.3672396). The intervals are two-sided 95% Clopper–Pearson intervals for the local data at each scale.

| α | Full APP failures | Local BLER | Local 95% interval | Approx. paper BLER |
|---:|---:|---:|---:|---:|
| 0.90 | 0/100 | 0% | 0–3.62% | 0.0052% |
| 0.95 | 0/100 | 0% | 0–3.62% | 0.034% |
| 1.00 | 0/100 | 0% | 0–3.62% | 0.142% |
| 1.05 | 0/200 | 0% | 0–1.83% | 0.572% |
| 1.10 | 0/200 | 0% | 0–1.83% | 2.18% |
| 1.15 | 0/100 | 0% | 0–3.62% | 6.46% |
| 1.20 | 6/100 | 6% | 2.23–12.60% | 17.40% |

The posterior run recovered all 51 historical Full APP failures in the 500-block pilot. The higher-scale estimates lie below the published curve. The local fixed block counts have limited resolution at small error rates. The paper stopped at 100 errors per point. Its precise feedback formula and random graph remain unconfirmed. Posterior feedback is the chosen local protocol. See the [audit](../audit/README.md) for the distinction from conventional extrinsic feedback.

## What was reused

| Cohort | Matrix seed | Trial stream prefix | α values | Blocks per α |
|---|---:|---:|---|---:|
| low | 1 | 739856 | 0.60, 0.80, 0.90, 1.00 | 12 |
| fig14 | 0 | 0 | 0.90, 0.95, 1.00, 1.05, 1.10 | 100 |
| waterfall | 0 | 481203 | 1.05, 1.10, 1.15, 1.20 | 100 |

The generator seed is [prefix, 100 × α, zero-based block index]. Each row in [blocks.csv](../../../results/tables/posterior_suite/blocks.csv) has a source label.

- **1,600 existing posterior measurements** were imported unchanged from the [higher-error run](../../../results/tables/posterior/blocks.csv), including original times.
- **594 first-round results** were remeasured and checked against the earlier runs. The 176 low-error outcomes and 418 Full APP pilot outcomes stopped before feedback was used.
- **82 Full APP posterior retries** were remeasured. All per-round error counts, parity outcomes, total iteration counts and round counts matched the [paired replay](../../../results/tables/fig14/feedback/paired.csv).
- **16 low-error retries** needed fresh posterior results. **1,500 missing outcomes** came from running D-APP, AGP and D-AGP on the 500 original Figure 14 blocks.

Remeasuring all 548 blocks in the first two studies keeps the timing protocol consistent within each study. The 676 repeated measurements count once. The analysis checks source hashes, paired keys, round limits, first-round agreement and the 3,792 unique method outcomes.

## Decoder and timing protocol

The simulated CH-1 channel uses 100 reads per word and 16 words of 128 w41 composite symbols. The GF(256) LDPC code has N = 2,048, M = 768 and K = 1,280, with column degree two. Each method starts with a uniform prior and allows up to 20 rounds of 20 LDPC iterations. Zero syndrome stops decoding. Any symbol mismatch against the transmitted word counts as a block error. AGP uses a separate 48-word calibration sample at each scale and a 97th-percentile threshold.

After an unsuccessful LDPC round, form the posterior at each position as

```text
posterior = normalize(max(inner_likelihood, 1e-12) × ldpc_extrinsic)
```

Full APP and AGP use this distribution directly. D-APP and D-AGP use the normalized geometric mean of the posterior and the previous feedback, starting from uniform. The damping weight is 0.5. Every normalization is over the 256 symbols of one position.

The low-error and pilot runs share the initial pass within each method pair. The first APP and LDPC results are identical before feedback, and only read-dependent cached inputs persist across branches. The two paths then have distinct priors. Each method is charged the full first-round duration plus its own retries. The independent higher-error measurements timed each method separately. Timers cover online preparation, APP, LDPC, syndrome tests, feedback and retries. They exclude offline calibration, channel simulation, encoding and disk I/O. The older driver includes a small amount of extra loop and diagnostic work.

The [five-worker run](../../../results/protocols/posterior_suite/last_run.json) completed 548 blocks in **178.33 seconds of wall time**. Sharing eliminated 1,096 duplicate first rounds, leaving 1,760 actual rounds. The [method profile](../../../results/tables/posterior_suite/profile.csv) charges 1,416.47 seconds across methods. Removing the shared cost once per pair yields 834.79 summed worker seconds. The [stage breakdown](../../../results/tables/posterior_suite/stages.csv) counts each execution once.

## Checks and optimization

Run the optional checks from the project root in the same environment as the [main commands](../README.md). The checks replace their own diagnostic CSVs. Their data are excluded from BLER.

```sh
python3 -m posterior_suite.validate
python3 -m posterior_suite.check_paths
```

- [Timing check](../../../results/tables/posterior_suite/validation.csv) compares four independent calls with two shared first rounds on eight identical inputs, alternating which version runs first. All 32 endpoints matched for round count, total iterations, final symbol errors, parity, first-round errors and first-round iterations. Combined serial time fell from 15.92 to 9.73 seconds, a 38.9% reduction for this sample. This measures simulation cost when comparing four methods. A single decoder receives no speedup from sharing.
- [Trace check](../../../results/tables/posterior_suite/path_checks.csv) covers three difficult higher-error inputs, including an undetected error and retries at the round limit. The SHA-256 digests of inner likelihoods, hard decisions and LDPC extrinsics matched between shared and separate execution for all 134 method rounds. Parity flags and iteration counts matched too.
- APP accounted for 67.8% of measured decoder work, LDPC for 26.0%, preparation for 5.6% and posterior updates for 0.26%. The next useful target is the native APP kernel, especially repeated memory allocations or data movement. Keep double precision and the current arithmetic order. The [rounding sensitivity test](../../../results/evidence/audit/sensitivity.log) shows why compiler reassociation or fused arithmetic needs separate regression testing.
