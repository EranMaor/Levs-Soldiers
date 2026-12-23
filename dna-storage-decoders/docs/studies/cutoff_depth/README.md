> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

# Choosing D-AGP cutoffs for 60–100 reads

[Fresh-block comparison](../../../results/figures/cutoff_depth/comparison.png) · [All policies](../../../results/figures/cutoff_depth/policies.png) · [BLER and seconds](../../../results/tables/cutoff_depth/summary.csv) · [Paired differences](../../../results/tables/cutoff_depth/paired.csv) · [Per-scale cutoffs](../../../results/tables/cutoff_depth/cutoffs.csv)

## Results on 1,160 fresh blocks

**The most useful single rule was Q97 for the initial pass followed by Q99.9 on every retry.** It decoded all 1,160 fresh blocks in 1,173.7 seconds. The five pairs selected on the earlier tuning inputs took 32.5 seconds less in total and failed once. The original and selected policies both missed this block at 80 reads, α = 1.10, index 121. D-APP missed it too. Both policies using Q99.9 throughout the retries recovered it.

| Policy | Failed blocks | Observed BLER | Decoder seconds | Mean LDPC iterations |
|---|---:|---:|---:|---:|
| D-APP | 5 | 0.431% | 1,746.2 | 20.62 |
| Original Q97 | 6 | 0.517% | 1,233.7 | 25.27 |
| Q97 → Q99.9 | 0 | 0% | 1,173.7 | 21.67 |
| Q99.9 throughout | 0 | 0% | 1,268.5 | 19.92 |
| Interpolated percentile throughout | 2 | 0.172% | 1,159.3 | 21.69 |
| Selected by depth | 1 | 0.086% | 1,141.2 | 20.43 |

All failures were at the upper endpoints. There were no incorrect words that passed parity. Q97 → Q99.9 recovered all six original D-AGP failures with no new losses (unadjusted paired p = 0.031). The selected pairs recovered five with no new losses (p = 0.063). Comparing the selected pairs with Q97 → Q99.9 gives just one discordant block (p = 1). These results support a speed comparison. They leave the ranking of rare error probabilities uncertain. Zero failures among the 100 blocks at an individual upper endpoint gives a two-sided 95% exact upper BLER limit of 3.62%.

### Performance by depth

Each method column reports **failed blocks / total decoder seconds** for the same fresh inputs. The ratio and 95% paired interval divide selected decoder time by original Q97 time.

| Reads | Blocks | D-APP | Q97 | Selected | Q97 → Q99.9 | Selected time ratio [95% interval] |
|---:|---:|---:|---:|---:|---:|---:|
| 60 | 240 | 3 / 337.2 | 5 / 303.8 | 0 / 229.3 | 0 / 234.0 | 0.755 [0.674, 0.842] |
| 70 | 240 | 1 / 301.7 | 0 / 219.1 | 0 / 204.2 | 0 / 224.4 | 0.932 [0.891, 0.972] |
| 80 | 240 | 1 / 324.0 | 1 / 218.8 | 1 / 215.7 | 0 / 220.5 | 0.986 [0.951, 1.024] |
| 90 | 220 | 0 / 382.5 | 0 / 237.4 | 0 / 224.8 | 0 / 234.7 | 0.947 [0.905, 0.987] |
| 100 | 220 | 0 / 400.8 | 0 / 254.7 | 0 / 267.2 | 0 / 260.1 | 1.049 [0.993, 1.120] |

At 60 reads, the selected pair cut mean LDPC iterations from 36.88 to 22.11 and saved 24.5% of total time. The selected pairs also showed measured improvements at 70 and 90 reads. At 80 and 100 reads the intervals include equal time. At 100 reads Q97 had the lowest observed total, even though the selected pair used 4.6% fewer LDPC iterations. At high depth a wider candidate list can cost more APP time than the saved LDPC iterations justify. The measured differences at those two depths are too small to recommend replacing Q97 for speed alone.

The selected pairs took 7.5% less time than Q97 overall (95% interval for the time ratio 0.893–0.957) and 34.6% less than D-APP. Roughly 80% of the saved seconds relative to Q97 came from 60 reads. On the balanced grid of 760 blocks the time reduction versus Q97 was 5.2% (ratio interval 0.908–0.984). The selected pairs and the earlier interpolation performed similarly on total time (ratio interval 0.960–1.009). The precise lookup table has no clear timing advantage over the simpler interpolation.

Q97 → Q99.9 took 4.9% less total time than Q97 and 32.8% less than D-APP. Its advantage over Q97 mainly came from reducing costly retries. The first-pass decisions and the 601 blocks reaching round two were identical. The median paired time ratio was 0.996. Runtime fluctuated during the run, so every timing was retained and [paired.csv](../../../results/tables/cutoff_depth/paired.csv) includes both the ratio of totals and the median within-block ratio.

## Selection

We tested separate screening thresholds for the initial APP pass and subsequent passes with LDPC posterior feedback. All pairs below were selected before the new inputs were decoded. Q denotes a percentile of the negative log screening weight of the correct symbol on independent calibration words. A higher percentile lets more candidates through. The resulting number of retained symbols varies by position.

| Reads | Error scales α | Initial | Retry | Tuning seconds | Runner-up | Runner-up seconds |
|---:|---|---|---|---:|---|---:|
| 60 | 0.65–1.00 | Q99.5 | Q99.9 | 44.87 | Q98 → Q99.9 | 44.92 |
| 70 | 0.70–1.05 | Q98.74 | Q99.9 | 44.92 | Q97 → Q99.9 | 45.05 |
| 80 | 0.75–1.10 | Q98 | Q99 | 46.00 | Q98 → Q99.9 | 46.06 |
| 90 | 0.85–1.15 | Q97 | Q99 | 45.62 | Q97 → Q99.9 | 46.47 |
| 100 | 0.90–1.20 | Q97 | Q99 | 47.65 | Q98 → Q99.9 | 47.84 |

Each selected policy and runner-up had zero failures in its tuning data. Small timing gaps mean that the precise percentiles are uncertain. Q98.74 comes from the earlier depth interpolation rule. Its decimal precision reflects the interpolation formula.

The [screening data](../../../results/tables/cutoff_depth/screen.csv) cover 14 pairs at 100 reads and 16 at the other depths. They include fixed Q95, Q97, Q98, Q99, Q99.5 and Q99.9, the same initial thresholds followed by Q99.9, Q97 or Q98 followed by Q99, and Q99 followed by Q97. Below 100 reads we also tested the earlier interpolated quantile throughout and with Q99.9 on retries. The interpolation is 97 + 2.9 × (100 − r)/50 in percentile units.

Selection used 12 randomly sampled saved blocks per Figure 14 condition, 456 total. Another 17 distinct blocks captured all remaining historical D-APP or original D-AGP failures in this grid. We minimized failed blocks across these 473 inputs, breaking ties by lowest total decoder time on the 456 random inputs. The diagnostic cases were excluded from the timing criterion. This deliberately enriched selection set does not estimate population BLER.

Within the search only, policies with an identical first pass shared that calculation and were charged its full time. Every retry branch began with that same state. Q97 outcomes were checked against the historical [Figure 14 data](../../../results/tables/fig14_all/blocks.csv). The [frozen selection](../../../results/protocols/cutoff_depth/frozen.json) records the winners and the digest of the search data. The new inputs play no part in selection.

## Fresh-block experiment

The validation set contains 1,160 new block and read realizations. Each of the 38 Figure 14 conditions contributes 20 blocks, then the largest α at each of the five depths contributes another 80. This gives 240 matched blocks each at 60, 70 and 80 reads, and 220 each at 90 and 100. Error scales increase in steps of 0.05 within each depth. The combined results intentionally give extra weight to the hardest published point at every depth.

The six method labels correspond to full-candidate D-APP, the original Q97 throughout, Q97 followed by Q99.9 from the [50-read investigation](../pruning50/README.md), Q99.9 throughout, the interpolated percentile throughout, and the newly selected pair. At 100 reads the interpolation equals the original Q97 and the two labels share one result. There were 6,740 distinct validation decodes. For each input the timer and decoder cache start afresh for every distinct policy. The order rotates across blocks. All arms see exactly the same transmitted block and reads within a trial.

The channel and code follow the existing simulation. CH-1, GF(256), N = 2,048, M = 768, LDPC matrix seed 0 and 16 words of length 128 are fixed. The initial distribution is uniform. Retries use the normalized geometric mean of the previous prior and the LDPC posterior, with a 10⁻¹² floor on inner likelihoods before the posterior update. The maximum is 20 rounds with 20 LDPC iterations each. Parity stops decoding. Any incorrect symbol at termination counts as a block error, including a wrong codeword that passes parity.

Cutoffs use 48 independent calibration words per depth and α, giving 6,144 correct-symbol scores. The initial minimum screening weight equals exp(−cutoff). The retry threshold is applied after multiplying by the feedback prior and normalizing again. A highest-scoring candidate is always retained. The same 1% total message mass is shared uniformly among omitted symbols whenever any were omitted. Q99.9 depends on a tail of roughly six calibration scores, so its stability under recalibration deserves testing.

The input seeds are [481203, 100α, index, r] below 100 reads and [481203, 100α, index] at 100. Historical indices range from 0 to 99. Validation uses 100–119 for each scale and 120–199 at each upper endpoint. Selection indices were sampled without replacement using [76051, r, 100α]. Calibration seeds are [70311, r, 100α]. The independent validation inputs use the same fixed matrix and channel model as tuning.

### Timing and uncertainty

Total decoder seconds sum timings over matched inputs, including first passes, preparation, APP, LDPC, feedback, retries and failures. Offline calibration, input generation, diagnostics and writing checkpoints are excluded. Five local workers run different blocks concurrently. Per-method times are different from elapsed wall time for the full experiment. Runtime comparisons use the new run only.

Time ratios divide a policy's total seconds by its reference's total. The paired bootstrap uses 5,000 draws and stratifies by depth, error scale and whether a sample was an extra upper-endpoint block. The same indices are resampled for all methods. These intervals describe sampling variability across blocks within one run. They do not measure differences in system load between runs. BLER limits are 95% Clopper–Pearson intervals for individual conditions. Aggregates over multiple conditions describe this design. Exact paired McNemar tests have no multiple-testing adjustment. Small failure counts give limited power to distinguish policies.

## Files and use

- [Totals and per-scale results](../../../results/tables/cutoff_depth/summary.csv) use group all for all 1,160 inputs, balanced for the first 20 at each point, peak for all 100 at each upper endpoint and scale for the other individual points. Groups overlap. The r column identifies one depth or the pooled result.
- [Paired measurements](../../../results/tables/cutoff_depth/paired.csv) count rescues and losses relative to the named baseline. [Block outcomes](../../../results/tables/cutoff_depth/blocks.csv) contain one row per actual run. [Cutoff values](../../../results/tables/cutoff_depth/cutoffs.csv) give both negative log thresholds and normalized minimum weights.
- [Verification log](../../../results/evidence/cutoff_depth/verification.txt) covers validation table checks and decoder replays. The tuning run took 558 seconds and the validation run took 1,558 seconds on five workers, excluding the subsequent verification.
- [Opt-in decoder](../../../code/experiments/cutoff_depth/policy.py) reads the selected pairs from frozen.json and uses the same optimized kernels. Call install() in an isolated worker as in the existing depth experiments. The original D-AGP defaults are unchanged. The decoder accepts the existing code, the 16 groups of reads and integer 100α. It does not need the transmitted symbols. The selected option covers 60–100 reads. The retry option also delegates to the existing decoder at 50 reads.

```python
from cutoff_depth import policy
policy.install()
guess, parity_ok, iterations_by_round = policy.decode(code, words, a100=95)
retry_guess, retry_ok, retry_iterations = policy.decode(code, words, a100=95, strategy='retry')
```

Run these commands at the project root in the original arm64 Python environment with the saved native kernels, calibration sources, LDPC cache and Figure 14 reference data. Checkpoint manifests protect the sources and numerical environment. The drivers verify existing checkpoints and fill missing jobs. Selection rejects a change to the saved winners or their supporting data.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m cutoff_depth.screen
python3 -m cutoff_depth.select
python3 -m cutoff_depth.validate
python3 -m cutoff_depth.analyze
python3 -m cutoff_depth.plot
python3 -m cutoff_depth.verify
```
