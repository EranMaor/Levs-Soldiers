> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

# Four posterior decoders on the Figure 14 grid

[Interactive comparison](../../../results/figures/fig14_all/explore.html) · [Vector figures](../../../results/figures/output/pdf/figure14-posterior.pdf) · [Curves](../../../results/figures/fig14_all/figure14.png) · [Point values](../../../results/figures/fig14_all/by_depth.png) · [100-read extension](../../../results/figures/fig14_all/low100.png)

The comparison uses all 46 operating points in [Kaneko and Shibata, IEEE Access 14 (2026), p. 39071, Figure 14](https://doi.org/10.1109/ACCESS.2026.3672396). The colored dashed lines are digitized APP values from the article. The symbols and solid segments are simulations using the project's posterior-feedback rule. The paper describes soft feedback without fully specifying that rule. An exact numerical replication remains unconfirmed.

## Main results

Each entry is a count of failed blocks summed over the published α values for that depth. Each α has 100 blocks. The two time columns are means across those same blocks, including retries and failures. Different depths cover different α ranges. To compare read depths at the same α, use the [per-point results](../../../results/tables/fig14_all/summary.csv).

| Reads | α in steps of 0.05 | Blocks | Full APP | D-APP | AGP | D-AGP | D-APP s/block | D-AGP s/block |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | 0.60–0.95 | 800 | 20 | 7 | 359 | 65 | 1.078 | 1.728 |
| 60 | 0.65–1.00 | 800 | 14 | 3 | 101 | 4 | 0.914 | 0.767 |
| 70 | 0.70–1.05 | 800 | 10 | 6 | 63 | 1 | 0.958 | 0.663 |
| 80 | 0.75–1.10 | 800 | 1 | 3 | 29 | 0 | 0.973 | 0.652 |
| 90 | 0.85–1.15 | 700 | 4 | 0 | 36 | 1 | 1.123 | 0.776 |
| 100 | 0.90–1.20 | 700 | 6 | 3 | 32 | 1 | 1.213 | 0.760 |
| All published points | | 4,600 | 55 | 22 | 620 | 72 | 1.038 | 0.896 |

At 50 reads, D-AGP corrected four blocks that D-APP failed on and lost 62 others. At α = 0.95 alone, the two methods had 46 and five failures, respectively. Across the published points at 60–100 reads, D-AGP had seven failures in 3,800 blocks and D-APP had 15. The depth split is descriptive and was identified after examining the outcomes. The results give no universal cutoff or guarantee of equivalent reliability.

On the 1,300 newly measured 100-read blocks from α = 0.20 through 1.00, Full APP, D-APP and D-AGP had no observed failures. AGP failed at α = 0.30 on index 86 and at 0.95 on index 23. [Separate replays](../../../results/tables/fig14_all/low_replays.csv) with fresh read-dependent computations reproduced each failure. At 0.30, undamped AGP ended with two erroneous symbols excluded from the candidate set. In D-AGP, a true symbol reentered in round five and LDPC recovered the block. At 0.95, D-AGP recovered the block in round two. These two examples illustrate possible behavior without establishing a causal mechanism.

The observed zero-error cells are shown in separate strips under the logarithmic plots. Each strip uses the legend colors in order of increasing depth. The exact two-sided 95% interval for 0/100 is 0–3.62%. The paper's Table 4 instead stops after 100 decoded blocks with errors at each operating point. Local results do not resolve the paper's rare-error tail. For example, its 100-read point at α = 0.90 is approximately 0.0052%. At α = 1.20 the same curve gives about 17.4%, compared with six failures in 100 locally for Full APP.

## What was run

- The 5,200 new matched blocks consist of 1,300 at 100 reads and 3,900 at 50–90 reads. The 100-read sweep was extended to α = 0.20, 0.30, 0.40, 0.50 and 0.60–1.00 in steps of 0.05. The existing [700-block waterfall](../posterior_waterfall/README.md) contributes α = 1.05–1.35. Four of those seven points belong to the published grid. The earlier low-error pilot and separate Figure 14 pilot are excluded. There are 5,900 distinct blocks, 23,600 method outcomes and 59 conditions in total.
- Each block uses the same seed-zero GF(256) LDPC matrix, N = 2,048, M = 768, CH-1 and 16 w41 words of length 128. The same encoded block and simulated reads are passed to all four methods at a given condition and index. Test seeds are [481203, 100α, index] for r = 100 and [481203, 100α, index, r] otherwise. Indices are 0–99. Screening uses the existing 97th-percentile rule with 48 independent training words per condition.
- Each decoder starts uniform. The posterior is obtained from the product of the inner likelihood floored at 10⁻¹² and the LDPC extrinsic distribution, normalized by position. D-APP and D-AGP use the normalized geometric mean with the previous feedback. Each method gets at most 20 rounds with at most 20 LDPC iterations each. Any wrong symbol is a block error, including an incorrect word that passed parity.
- At 100 reads each decoder is timed separately. At lower depths the paired runner reuses the identical first round of Full APP and D-APP, and separately the identical first round of AGP and D-AGP. It charges the full first-round cost to each method and computes subsequent branches independently. Thus the sum of method times includes repeated first-round charges. All timings cover online preparation, APP, LDPC, feedback and retries. Timing comparisons within the same condition are most informative. The two new runs used five workers and recorded 592 and 3,172 seconds on the monotonic timer. There were gaps in calendar time between checkpoints. These durations exclude periods when that timer was suspended.
- Pointwise 95% BLER limits are Clopper–Pearson intervals. Mean-time intervals use 5,000 paired bootstrap draws per operating point. No pseudocount is used. Summaries across different α values are descriptive. Paired p-values are exact two-sided McNemar tests with no multiplicity adjustment.
- [Reference checks](../../../results/tables/fig14_all/depth_checks.csv) compare all six native depth specializations against NumPy for full and pruned APP under uniform and nonuniform priors. The largest probability difference was 1.51 × 10⁻¹⁴ and all hard decisions matched. [Verification](../../../results/evidence/fig14_all/verification.txt) also independently reruns all four methods on the first block of the largest plotted α at each new depth and checks saved counts and total times.

## Data and regeneration

[Point estimates and intervals](../../../results/tables/fig14_all/summary.csv) · [100-read data](../../../results/tables/fig14_all/r100.csv) · [Group totals](../../../results/tables/fig14_all/totals.csv) · [Paired comparisons](../../../results/tables/fig14_all/paired.csv) · [Block outcomes](../../../results/tables/fig14_all/blocks.csv) · [Digitized reference](../../../results/tables/fig14_all/reference.csv)

The group column distinguishes points from the paper and extra measurements. In totals.csv, published indicates the Figure 14 grid, new_low100 refers to the 13 new 100-read scales, below_090 uses the 10 scales through 0.85 and all100 includes the complete 20-scale 100-read study.

Use the same Python, NumPy, macOS arm64 binaries and matrix cache recorded in protocol100.json and protocol_shallow.json. The source paper is only needed to repeat the optional extraction in fig14_all.extract. The figures use ReportLab vector drawing with macOS Arial. Plotting from the saved CSVs requires the project imports. Run these commands at the project root.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m fig14_all.check_depths
python3 -m fig14_all.low
python3 -m fig14_all.run
python3 -m fig14_all.analyze
python3 -m fig14_all.verify
python3 -m fig14_all.replay
python3 -m fig14_all.plot
python3 -m fig14_all.explore
```

The two runners validate and skip existing checkpoints. For a fresh build use a separate working copy with new output directories and no previous experiment manifests for these runners. Run `python3 -m fig14_all.build` there to compile the five APP specializations from the existing kernels.cpp. The build changes the fixed read-count constant and leaves the original LDPC library and 100-read kernel in place. A changed binary or numeric environment may alter individual trajectories.
