> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# GD-64 and Adaptive Geometric Pruning

This is an initial simulation release. The four-page PDF gives the manuscript outline. No earlier pilot timings are pooled here. This implementation adapts the repository's gd_geo decoder and bounded CH-1 simulator. The comparator is the repository's vectorized full APP implementation. An independent implementation check against the reference paper is still needed before publication.

## Run from this folder

Use Python 3.12 with requirements.txt. Scripts fix common numerical thread counts at one. Run one benchmark at a time. These commands resume the delivered batch.

    python study.py pilot
    python study.py screen --alphas .8 1 1.1 --depths 50 100 --count 6
    python study.py ablate --count 4
    python report.py
    python verify.py

For an independent replay, copy the Python sources into a new folder and run the same commands. The code matrix is generated on demand. To regenerate the PDF, outline.py uses ReportLab and Linux DejaVu Sans and Serif fonts.

Each data folder stores a source fingerprint, platform and calibration thresholds. One atomic JSON file contains the matched methods for a single unit. Increasing --count appends missing unit IDs. Do not pool different machines or code versions. Timings depend on machine load and measure online stages only. Setup, training, data generation, metrics and file I/O are excluded. Store CPU and BLAS information separately for new hardware.

## Proposed expansion, not run in this release

    python study.py screen --count 60
    python study.py ablate --count 64
    python study.py coded --count 30
    python report.py

The first two extend existing exploratory cells. The last uses independent coded seeds across six alpha values and 100 reads. Thirty blocks per cell are for locating the transition and estimating compute cost. Increase count only under a predeclared analysis plan. For a confirmatory run freeze settings, define an acceptable absolute excess BLER, and use fresh seeds if exploratory coded results influenced the design. Do not infer BLER equivalence from this pilot. Even with zero additional failures, bounding their probability below 1% at one-sided 95% requires at least 299 independent paired blocks per condition and method, before multiplicity adjustments. At high noise budget for four rounds per method. Record conditional retry time as well as goodput.

## Data contract

* study.py calibrates 48 independent uniform words per depth and alpha. GD-64 groups recipes by index modulo 64. AGP thresholds normalized geometric scores with exponent 1, ridge 4, nominal 3% exclusion and a uniform 1% tail. Oracle alignment never enters selection. GD-16, fixed 128 highest geometric scores, 1% and 5% exclusion targets and zero output tail are uncoded controls. The fixed control uses the same scores as AGP to isolate list size. The zero-tail metric still uses a numerical floor.
* pilot and coded use independent codewords (2,048 symbols, 1,280 information symbols, GF(256), degree 2, code seed 1), 16 words per block. First-round approximate methods restart full and uniform on failed parity. Full rounds use extrinsic feedback, with a four-round total cap and 20 LDPC iterations per round. This is a comparison of decoder policies, including fallback. Screen and ablate use independent 128-symbol words without LDPC.
* trials.csv holds per-method records, ordered seeds, first-pass SER counts, true exclusions, active drift counts and first-pass rate curves. For GD, excluded measures lost groups (none) and output_k is 256. recovered counts initially excluded symbols correct after the first LDPC call. rounds.csv holds stage times, parity and exact symbol errors at each coded attempt. Source JSON retains both.
* summary.csv and stage-specific extracts average within each condition. Speedup divides summed paired full time by summed method time. Intervals resample 3,000 sets of whole paired units. BLER intervals are two-sided exact 95%. added_upper95 is the exact one-sided upper limit on P(method fails, full succeeds), a conservative bound for excess BLER. No multiple-comparison adjustment is applied. Goodput credits 10,240 bits per exactly recovered block.
* With uniform symbols, rate_s is the mean of 8 + log2(q_true^s / sum(q^s)), floor 1e-12. The uncoded grid_gmi maximizes the mean over six positive scales and zero. This empirical symbol metric is exploratory, includes in-sample scale selection and does not prove an achievable channel capacity. Use fixed-scale rates or independently fit a scale for confirmation. Coded rates are diagnostics only. grid_loss is full minus approximation in bits per symbol.

## Evidence needed for the manuscript

1. Use screen.csv for depth and channel sensitivity, ablate.csv for controls, and trials.csv for variation across words.
2. Use coded-stage trials and rounds to plot paired failures, speed, goodput, and retry penalties. Plot incomplete pilot points separately. Report both absolute time and relative speed.
3. Validate the simulator and reference likelihoods independently. Test robustness to channel mismatch and code seeds before generalizing. The supplied driver fixes CH-1 and one code. No real reads have been evaluated.
