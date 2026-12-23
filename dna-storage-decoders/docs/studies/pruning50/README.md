> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

# D-AGP pruning at 50 reads

[Decoder comparison](../../../results/figures/pruning50/pruning.png) · [All eight error scales](../../../results/figures/pruning50/scales.png) · [Read-depth comparison](../../../results/figures/pruning50/depths.png) · [Tables and code](#data-and-reproduction)

## Results at 50 reads

**Relaxing the cutoff on retries recovered every original D-AGP failure.** The fastest single policy used Q99.9 throughout. All totals below include the time spent on failed decodes. Lower BLER and lower time are better.

| Policy | Failed / 800 | BLER | Decoder seconds | Blocks retried | Mean rounds |
|---|---:|---:|---:|---:|---:|
| D-APP | 7 | 0.875% | 654.2 | 272 | 1.72 |
| D-AGP Q97 | 65 | 8.125% | 1,112.4 | 685 | 3.86 |
| Linear | 16 | 2.000% | 649.4 | 384 | 2.19 |
| Q99 | 9 | 1.125% | 591.4 | 336 | 2.01 |
| Q99.5 | 6 | 0.750% | 542.2 | 298 | 1.84 |
| Q99.9 | 4 | 0.500% | 523.1 | 274 | 1.75 |
| Q99.9 first, Q97 on retries | 38 | 4.750% | 753.8 | 274 | 2.55 |
| Q97 first, Q99.9 on retries | 0 | 0.000% | 600.6 | 685 | 2.09 |

Relative to D-APP, Q99.9 throughout saved 20.0% of decoder time (paired 95% time ratio interval 0.739–0.861). It rescued five blocks and lost two others, with two shared failures. The BLER difference is inconclusive (exact paired p = 0.453). Q97 followed by Q99.9 rescued all seven D-APP failures and lost none (unadjusted p = 0.0156). Its observed 8.2% time saving is less certain (ratio interval 0.839–1.004). Selecting the best of several candidate rules on these blocks makes the comparison exploratory. Zero failures in 100 blocks at a particular α still permits a BLER as high as 3.62% under a two-sided 95% exact interval.

The time ranking changes with α. On the 600 blocks through α = 0.85, D-APP, Q99.9 throughout and Q99.9 on retries all had zero errors and took 314.5, 272.1 and 387.4 seconds respectively. On the 200 blocks at α = 0.90 and 0.95 they failed 7, 4 and 0 times and took 339.6, 251.0 and 213.2 seconds. These two ranges were inspected after seeing the data. A rule that switches between policies based on α needs validation on new blocks.

### Why the original decoder struggled

The original cutoff removed the transmitted symbol from the first APP calculation at 64.24 positions per block on average. Loosening only the first round reduced this to 2.92 positions but left 38 block failures. Keeping the original first round and changing only the retries left zero. This comparison isolates the effect of the cutoff after LDPC feedback starts.

At **α = 0.95**, all 100 blocks in both Q97-first variants reached round two with identical first-round results. Their first passes omitted 6,912 true symbols in total. The table shows the effect of changing only the retry cutoff.

| Measurement | Q97 retries | Q99.9 retries |
|---|---:|---:|
| Candidates per position on round two | 24.30 | 58.93 |
| Previously omitted true symbols restored | 3,751 (54.3%) | 6,362 (92.0%) |
| Newly omitted true symbols | 2,735 | 1,661 |
| True symbols omitted per block on round two | 58.96 | 22.11 |
| Wrong symbols per block after round-two LDPC | 739.77 | 405.46 |
| Blocks decoded by round two | 1 | 32 |
| Final failed blocks | 46 | 0 |
| Total seconds for all 100 blocks | 428.2 | 122.5 |

The retry mask uses feedback derived from an already pruned distribution. A weak weight can therefore keep a correct symbol out of subsequent APP calculations. Allowing more candidates on the next pass restored many correct symbols and improved LDPC convergence. The cutoff changes the full likelihood distribution, so the restoration counts alone do not identify the cause of every correction.

Across all 800 blocks, Q97 spent 350.0 seconds in first rounds and 762.3 in retries. D-APP spent 361.6 and 292.5 seconds respectively. Q97 averaged 69.58 LDPC iterations versus 25.90 for D-APP. Its LDPC time alone rose from 277.9 to 742.2 seconds, more than offsetting the savings in the APP calculations. One original Q97 result passed parity with seven wrong symbols (α = 0.80, index 54). It counted as a block error.

### How strongly should the cutoff depend on depth?

At α = 0.95 the first Q97 mask excluded about the same number of transmitted symbols at every depth. The remaining LDPC errors and the need for repeated decoding varied substantially. D-APP also had many more residual errors on the 50-read blocks. This suggests that with fewer reads, less reliable evidence at the other positions makes it harder to correct a similar number of omissions.

| Reads | First Q97 omissions per block | Wrong symbols after first LDPC pass, D-APP | Wrong symbols after first LDPC pass, Q97 | Mean Q97 rounds | Q97 failures / 100 |
|---|---:|---:|---:|---:|---:|
| 50 | 69.12 | 970.11 | 1,179.00 | 11.74 | 46 |
| 60 | 61.40 | 473.45 | 535.28 | 2.24 | 0 |
| 70 | 56.96 | 172.46 | 111.50 | 1.35 | 0 |
| 100 | 63.60 | 10.88 | 9.69 | 1.10 | 0 |

Scaling the minimum weight in direct proportion to read depth helped but left 16 failures at 50 reads. At α = 0.95 the first-pass cutoff was 0.000857 under Q97. The linear rule reduced it to 0.000428, while Q99.9 admitted candidates down to 0.0000656. The looser rule on retries allowed a much larger change than the factor of two suggested by the read count alone.

The [depth experiment](../../../results/figures/pruning50/depths.png) also tested a smooth change in the calibration percentile. The table uses the same two α values at every depth. Each cell gives **failures out of 200 and total decoder seconds**.

| Reads | D-APP | Q97 | Linear | Q99.9 | Adaptive percentile |
|---|---:|---:|---:|---:|---:|
| 50 | 7 / 339.6 | 61 / 649.8 | 16 / 346.9 | 4 / 251.0 | 4 / 251.0 |
| 60 | 1 / 174.1 | 0 / 133.7 | 0 / 114.8 | 0 / 118.0 | 0 / 115.2 |
| 70 | 0 / 119.2 | 0 / 92.8 | 0 / 86.1 | 0 / 95.2 | 0 / 86.4 |
| 100 | 0 / 121.3 | 0 / 80.9 | 0 / 80.9 | 0 / 98.6 | 0 / 80.9 |

Using a looser percentile at low depth and returning to Q97 at 100 reads looks useful for speed. At the three additional high-α checks, Q99.9 throughout had zero failures at each depth. The adaptive percentile had 0, 1 and 1 failures at 60, 70 and 100 reads respectively. The small counts leave the reliability ranking uncertain. Only the 50-read study tested distinct cutoffs for the first round and retries.

## Design

The primary comparison uses the same 800 inputs as the [50-read Figure 14 study](../fig14_all/README.md). Each error scale from α = 0.60 through 0.95 in 0.05 steps contributes the same 100 block indices. Within a block, every decoder sees the same transmitted word and the same reads. The experiment uses CH-1, a fixed GF(256) LDPC matrix with seed 0, N = 2,048, M = 768 and 16 words of 128 symbols. The decoder checks parity after each round of up to 20 LDPC iterations and stops after at most 20 rounds. A block fails if any symbol differs from the transmitted word, including an undetected parity pass.

Both decoders use damped LDPC posterior feedback. The posterior is proportional to the LDPC extrinsic distribution times the inner likelihood floored at 10⁻¹². The next prior is the normalized geometric mean of that posterior and the previous prior, initially uniform. The LDPC settings and feedback rule are fixed throughout.

The 60-, 70- and 100-read checks use 100 blocks at each of α = 0.90, 0.95 and the largest Figure 14 scale at that depth (1.00, 1.05 and 1.20 respectively). Blocks match between methods within each condition. Inputs at different read depths are distinct. The 50-read values in those comparisons reuse the primary experiment. The two common scales separate the read-depth comparison from a change in α. The last published points stress each decoder at different α values.

### Cutoffs

D-APP computes the inner APP for all 256 symbols. D-AGP ranks symbols using the normalized weights from the approximate read model. On retries it multiplies these weights by the damped posterior prior and renormalizes. It keeps candidates whose negative log weight is at most the cutoff and always includes a maximum-weight candidate. The inner decoder allocates 99% of its outgoing mass to the retained symbols and shares 1% uniformly among omitted symbols when any were omitted. Omission skips a candidate's APP calculation for that round. A subsequent round can restore it.

A Q value denotes a percentile of the **transmitted symbol's negative log screening weight** over 6,144 calibration positions (48 independent words) at the target read depth and α. A larger percentile admits more candidates. It does not specify the fraction of 256 candidates kept. Every Q cutoff was calibrated without decoder feedback. Its coverage on retries can differ from its first-pass coverage. The Q99.9 cutoff depends on only about six calibration scores in the upper tail.

| Policy | First round | Later rounds |
|---|---|---|
| D-APP | All symbols | All symbols |
| Q97, original D-AGP | Q97 | Q97 |
| Linear | Q97 minimum weight × r/100 | Same |
| Q99, Q99.5, Q99.9 | Respective percentile | Same |
| First99.9 | Q99.9 | Q97 |
| Retry99.9 | Q97 | Q99.9 |

The linear rule changes the minimum **weight**. For a Q97 negative log cutoff c, the new cutoff is c + ln(100/r). The second depth rule, Adaptive, interpolates the **percentile** as q(r) = 0.970 + 0.029 × clip((100 − r)/50, 0, 1). It uses Q99.9, Q99.32, Q98.74 and Q97 at 50, 60, 70 and 100 reads. Both rules apply to every round. Where policies coincide they use a single physical measurement. No production default was changed.

### Interpretation and timing

The same 800 blocks motivated the investigation and were used to compare policies. Comparisons across the eight equally weighted scales are descriptive. These data cannot establish the optimal threshold or generalization to a new matrix or unseen blocks. BLER limits for individual scales use two-sided 95% Clopper–Pearson intervals. Exact two-sided McNemar tests compare paired failure outcomes, without correction for multiple comparisons. Runtime ratios use total seconds for the method divided by total seconds for its reference. Percentile intervals use 5,000 paired bootstrap draws stratified by α. They describe variability across blocks in this run and omit between-run machine variability.

All arms are independently timed in the same local run at each depth, including D-APP and the original D-AGP. Each starts with a fresh per-decode cache. The primary rotation places each method in each execution slot exactly 100 times. Five workers decode different blocks. Times include read packing, online screening, inner APP, LDPC, posterior updates, retries and failures. They exclude offline calibration, input generation, diagnostics and checkpoint writes. First-round seconds plus retry seconds give total decoder seconds. The stage timers omit a small amount of Python overhead. The sum of individual decoder times differs from elapsed wall time under parallel execution. Earlier experiments used different timing schedules and machine conditions.

### Data and reproduction

- [Verification](../../../results/evidence/pruning50/verification.txt) covered 10,300 timed outcomes and reproduced all 800 retry-policy results, including every round's LDPC iteration count. The original D-APP and Q97 trajectories matched each saved round below 100 reads and the stored block summaries at 100 reads. Wall time on five workers was 1,116 seconds for the primary study and 623 seconds for the depth checks, excluding the separate replay.
- [Summary](../../../results/tables/pruning50/summary.csv) records each measured method at each scale, all 50-read totals and the two α subgroups. [Paired comparisons](../../../results/tables/pruning50/paired.csv) give recovered and lost blocks relative to each baseline and time ratios. [Common scales](../../../results/tables/pruning50/transfer.csv) include a measured_as column for identical endpoint rules.
- [Replay code](../../../code/experiments/pruning50/replay.py) implements the 50-read Q97 to Q99.9 decoder with only the code, reads and integer 100α at its interface. The [replay table](../../../results/tables/pruning50/replay.csv) records a separate pass over the same 800 inputs. Replays use the same native kernels and test reproducibility without supplying the transmitted word to the decoder. They provide no additional statistical trials.
- [Cutoffs](../../../results/tables/pruning50/cuts.csv) show the exact screening thresholds and the fraction of transmitted symbols omitted on the first pass. The negative log screening weights differ from the inner-decoder negative log likelihoods reported in the diagnostics.
- [Round diagnostics](../../../results/tables/pruning50/rounds.csv) describe only blocks still active at the start of each round. Compare later rounds carefully when active sets differ. The pairs Q97 and Retry99.9, and Q99.9 and First99.9, have identical histories through round one, so round two is matched within each pair.
- [Per-block outcomes](../../../results/tables/pruning50/blocks.csv) contain each actual decoder call once. The raw/ and transfer/ directories hold individual round records, timing components and protocol hashes. A seed of [481203, 100α, index, r] generates each input below 100 reads. At 100 reads the seed omits r. Calibration uses [70311, r, 100α].
- [Primary driver](../../../code/experiments/pruning50/run.py), [depth checks](../../../code/experiments/pruning50/depth_check.py), [adaptive configuration](../../../code/experiments/pruning50/depth_rule.py), [analysis](../../../code/experiments/pruning50/analyze.py) and [verification](../../../code/experiments/pruning50/verify.py) run from the project root. The [original study](../fig14_all/README.md) supplies the saved baseline paths and compiled depth kernels. The drivers validate saved checkpoints on rerun and fill missing blocks. Preserve the reference files, binaries and Python environment recorded in the protocol manifests.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m pruning50.run
python3 -m pruning50.depth_check
python3 -m pruning50.analyze
python3 -m pruning50.replay
python3 -m pruning50.verify
python3 -m pruning50.plot
```
