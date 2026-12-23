# Results guide

For the main comparison, filter [comparison.csv](tables/comparison.csv) by `study`, `r` and `alpha`. Every row represents one method at one operating point. `total_s` sums measured per-block decoder time including retries. `mean_s` divides by the number of blocks. BLER is the fraction of blocks with at least one wrong symbol, even if parity passed.

## Posterior feedback on Apple silicon

| Study | Scope | Results |
|---|---|---|
| Figure 14 and extensions | 59 conditions × 100 matched blocks × four methods. Includes 46 points from the article | [Interactive chart](figures/fig14_all/explore.html) · [summary and intervals](tables/fig14_all/summary.csv) · [individual outcomes](tables/fig14_all/blocks.csv) · [reference](tables/fig14_all/reference.csv) |
| 100 reads | 20 error scales including the low-error measurements | [Chart](figures/fig14_all/low100.png) · [table](tables/fig14_all/r100.csv) |
| Waterfall | 700 matched blocks at 100 reads, α from 1.05 to 1.35 | [Chart](figures/posterior_waterfall/waterfall.png) · [summary](tables/posterior_waterfall/summary.csv) · [pairs](tables/posterior_waterfall/paired.csv) |
| Initial high-error study | 400 of the 700 waterfall blocks | [Chart](figures/posterior/comparison.pdf) · [blocks](tables/posterior/blocks.csv) |
| Earlier combined suite | 948 blocks across three streams, including those 400 | [Chart](figures/posterior_suite/comparison.png) · [summary](tables/posterior_suite/summary.csv) · [stage times](tables/posterior_suite/stages.csv) |
| IEEE paper | Fixed-protocol analysis with overlap removed | [Data](tables/paper/ieee/data/) · [figures](figures/paper/ieee/figures/) · [paper](../docs/papers/output/pdf/D-AGP-IEEE.pdf) |

The 700 waterfall blocks are already inside the 5,900-block grid. Avoid summing these studies. At smaller depths the two variants in each family share the identical first round and each is charged its full time. Adding method totals does not give elapsed wall time. The 100-read main study times each decoder independently.

The article's [Figure 14](https://doi.org/10.1109/ACCESS.2026.3672396) values are digitized estimates. The local feedback convention, matrix and random draws are experiment choices. See the [audit](../docs/studies/audit/README.md).

## Controls and pruning studies

| Question | Evidence |
|---|---|
| How did the low-error extrinsic controls perform? | [Summary](tables/summary.csv) · [blocks](tables/blocks.csv) |
| What changed with posterior feedback? | [Initial 500-block Figure 14 pilot](tables/fig14/comparison.csv) · [feedback summary](tables/fig14/feedback/summary.csv) · [retry pairs](tables/fig14/feedback/paired.csv) |
| Can the implementations be checked? | [Audit outputs](evidence/audit/) · [diagnostic tables](tables/audit/) · [native depth checks](tables/fig14_all/depth_checks.csv) |
| What happened at 50 reads? | [Eight policies on 800 blocks](figures/pruning50/pruning.png) · [results](tables/pruning50/summary.csv) · [transfer](tables/pruning50/transfer.csv) |
| Which thresholds were tested at 60–100 reads? | [Screening](tables/cutoff_depth/screen.csv) · [1,160 fresh validation blocks](tables/cutoff_depth/blocks.csv) · [policies](figures/cutoff_depth/policies.png) |
| What exists at 30–200 reads? | [Four-round pilot](tables/depth_curve/pilot.csv) · [kernel checks](tables/depth_curve/depth_checks.csv) · [19 training checkpoints](checkpoints/depth_curve/train.zip). **Incomplete.** No validated interpolation or final BLER curve. |

## Completed remote research

The Linux waterfall used **extrinsic** feedback, a separate random stream, and three methods. In the original waterfall CSVs only, `Full` = Full APP, `Damped` = D-APP and `AGP` = D-AGP. It did not include the undamped AGP arm. The 1,400 blocks span seven scales at 100 reads. They produced 4,200 method outcomes and 42,758 recorded round rows, including the shared rounds. The D-AGP failure count includes one parity-valid wrong codeword.

- [Waterfall plots](figures/remote/waterfall/results/waterfall.pdf) · [summary](tables/remote/waterfall/results/summary.csv) · [paired comparisons](tables/remote/waterfall/results/paired.csv) · [blocks](tables/remote/waterfall/results/blocks.csv) · [rounds](tables/remote/waterfall/results/rounds.csv) · [raw JSONs](checkpoints/remote/waterfall/raw.zip)
- [Six-method matched pilot](figures/remote/damped_study/results/matched.png) · [damping sweep and additional validation](tables/remote/damped_study/results/summary.csv) · [study design](../docs/studies/remote/damped_study/README.md)
- [Iterative feedback](tables/remote/iter_feedback/summary.csv) · [retry policies](tables/remote/agp_feedback/summary.csv) · [earlier BLER figures](figures/remote/bler_figures/comparison.pdf)
- [Adaptive pruning](tables/remote/adaptive_geo/) · [GD-64 comparison](tables/remote/gd_geo/) · [initial screens and ablations](tables/remote/paper_study/results/)

The original aggregate excerpts in [paper](tables/paper/) are retained for provenance. Use the full-precision recovered waterfall tables above for analysis. Remote plots and the two detailed waterfall tables were regenerated locally from the exported files. All fields in the regenerated summary and paired tables matched the originals within numerical tolerance.

## Integrity

Run `python tools/verify_results.py` from the repository root to check the main local outcome table and remote JSONs against their summaries. Add `--write` to rebuild the joint index. [Protocol files](protocols/) record seeds and versions. [Checkpoints](checkpoints/) are grouped by study. Some contain replay inputs or overlap other studies, so file counts do not measure independent sample size.
