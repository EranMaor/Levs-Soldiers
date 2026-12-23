# D-AGP novelty assessment

**Verdict — plausible algorithmic contribution in composite-symbol decoding.** The best claim is the construction of a cheap per-position candidate set for the synchronization-aware APP decoder and its revision across outer iterations. The literature reviewed below contains precedents for each broad idea. I found no report of this exact construction. This is a targeted literature review, not a patent clearance or a proof of priority.

## What the code does

The scope here is [posterior_run.py](../../code/experiments/posterior_run.py). The earlier [benchmark.py](../../code/experiments/audit/legacy/benchmark.py) damps extrinsic information alone, so its results should be reported separately.

1. [experiment.py](../../code/experiments/experiment.py) computes the probability that each observed coordinate came from each input position, conditioned on the final read length using a bounded drift Markov chain. [tune.py](../../code/experiments/tune.py) groups base counts by length, then solves a joint ridge regression around the mean substitution-adjusted mixture with penalty 4.
2. For Gram matrix G, set h to the diagonal of (G + 4I)⁻¹G. Compare each fitted deviation with h times each centered recipe using variance proportional to h(1−h). Normalize the resulting Gaussian scores over the alphabet. These are approximate screening weights.
3. [study.py](../../code/experiments/study.py) sets a cutoff at the 97th percentile of true-symbol negative log weights on 48 independent words per channel setting. [fast.py](../../code/optimized/fast.py) multiplies the cached weights by feedback, renormalizes and reapplies the cutoff each round, always keeping a maximizer. Calibration on initial scores gives no 97% guarantee after feedback.
4. The [APP kernel](../../code/optimized/kernels.cpp) works on the retained symbols. When any are omitted they share 1% of outgoing mass. All symbols are reconsidered next round. The new feedback is the normalized geometric mean of previous feedback and the LDPC posterior, starting from uniform. Re-entry is possible, but has not been measured here.

## Prior work and claim boundaries

| Prior work | What it covers | Remaining distinction |
|---|---|---|
| [Kaneko & Shibata, IEEE Access 2026](https://doi.org/10.1109/ACCESS.2026.3672396), Algorithm 1 and §IV-D | Composite-symbol APP under synchronization errors, soft outer feedback and GF(256) LDPC | The paper describes soft feedback without enough detail to identify the exact local convention. The screening step is the added component. |
| [Composite DNA soft decisions, 2024](https://doi.org/10.1002/advs.202402951) and [layered superposition, 2026](https://doi.org/10.3390/e28111203) | Likelihoods from mixture counts and reliability-aware decoding | D-AGP estimates mixtures under uncertain position alignment and screens the existing w41 alphabet. |
| [Composite Hedges Nanopores, 2024](https://doi.org/10.1038/s41467-024-53455-3) | Pruning hypotheses in composite DNA with indels | The object pruned there is a sequence path. Here it is the alphabet at each position inside APP. |
| [Mean-based trace reconstruction](https://arxiv.org/abs/1612.03148) and [Trellis BMA](https://arxiv.org/abs/2107.06440) | Inference from trace means and efficient multi-read trellis inference | The specific length-conditioned ridge estimate and local variance correction serve as a prefilter for a second decoder. |
| [Soft-input sphere decoding](https://arxiv.org/abs/0906.0840), [adaptive EMS](https://doi.org/10.1049/iet-com.2012.0616) and [Voicila et al.](https://perso.etis-lab.fr/declercq/PDF/ConferencePapers/Voicila_2007_ICC.pdf) | Prior-informed search, adaptive message truncation and compensation for omitted entries | These weaken broad claims about feedback-guided pruning and default weights. D-AGP screens before inner APP, leaving the outer FFT-SPA intact. |
| [Heskes, 2004](https://doi.org/10.1162/0899766041941943) | Log-domain damping in loopy belief propagation | Equal log weights yield the normalized geometric mean. Its interaction with screening is the empirical question. |

## Evidence and decisive tests

I recomputed totals and paired discordances from [400 matched blocks](../../results/tables/posterior/blocks.csv) across four equally weighted error scales. The [paired intervals and tests](../../results/tables/posterior/paired.csv) are from the existing analysis. Timings exclude offline calibration.

| Comparator | Failures versus 1 for D-AGP | D-AGP speedup (95% paired bootstrap interval) | Rescued / lost | Exact paired p |
|---|---:|---:|---:|---:|
| Full APP | 6 | 1.92× (1.70–2.18) | 5 / 0 | 0.0625 |
| D-APP | 3 | 1.64× (1.46–1.86) | 3 / 1 | 0.625 |
| AGP | 31 | 1.90× (1.69–2.12) | 30 / 0 | 1.86 × 10⁻⁹ |

D-APP controls for damping. D-AGP took more mean outer rounds (1.87 versus 1.77) yet ran faster. The data support a runtime gain on this setup and a reliability improvement over undamped AGP. They establish neither superiority nor equivalent reliability against full-alphabet decoding. One matrix, one read depth and few failures limit generalization.

**Most informative next experiment.** Hold damping, tail mass and decoder implementation fixed. Compare calibrated screening against fixed top-K at matched mean candidate count and a frozen first-round list. Then remove the local variance correction and compare against direct weighted counts without ridge inversion. Record candidate count, true-symbol exclusion and re-entry by round, time by stage and paired block failures across fresh matrices and read depths. Use a prespecified noninferiority margin and sufficient failures before claiming preserved reliability.

Search scope included the exact D-AGP name, composite-symbol synchronization decoding, composite DNA soft decisions and pruning, mean-based trace reconstruction, iterative soft-input search, nonbinary message truncation and log-domain damping. The baseline paper was checked in local full text. Other comparisons use public papers, abstracts and indexed excerpts. No exhaustive patent or paywalled database search was performed.
