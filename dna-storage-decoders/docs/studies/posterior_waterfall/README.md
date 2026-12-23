> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

# Posterior waterfall on 700 matched blocks

[Plot](../../../results/figures/posterior_waterfall/waterfall.png) · [Vector plot](../../../results/figures/posterior_waterfall/waterfall.svg) · [BLER and timing](../../../results/tables/posterior_waterfall/summary.csv) · [Paired comparisons](../../../results/tables/posterior_waterfall/paired.csv) · [Decoder outcomes](../../../results/tables/posterior_waterfall/blocks.csv)

## Results

The 300 new blocks took [28 minutes 1 second](../../../results/protocols/posterior_waterfall/timing-000.json) on five local workers. Each cell below gives observed BLER and total decoder seconds, including failures.

| α | Full APP | D-APP | AGP | D-AGP |
|---|---:|---:|---:|---:|
| 1.25 | 17% / 604.49 | 5% / 374.85 | 62% / 593.11 | 4% / 201.46 |
| 1.30 | 34% / 950.59 | 19% / 600.52 | 77% / 740.94 | 14% / 318.07 |
| 1.35 | 66% / 1,343.11 | 47% / 1,123.30 | 98% / 867.50 | 48% / 605.80 |
| 300 new blocks | 39.00% / 2,898.19 | 23.67% / 2,098.67 | 79.00% / 2,201.56 | 22.00% / 1,125.33 |
| 700 blocks, α = 1.05–1.35 | 17.57% / 3,621.98 | 10.57% / 2,719.20 | 38.29% / 2,918.62 | 9.57% / 1,502.84 |

On the extension, D-AGP used 61.2% less time than Full APP and 46.4% less than D-APP. The corresponding paired speedups were 2.58× (95% interval 2.39–2.77) and 1.86× (1.70–2.03). D-AGP corrected 59 Full APP failures while losing eight blocks that Full APP decoded correctly. Against D-APP the corresponding counts were 30 and 25 (exact paired p = 0.590). The data establish a time saving on this setup. The BLER difference between the damped methods remains uncertain.

The [independent verification](../../../results/evidence/posterior_waterfall/verification.txt) reproduced all four new wrong outputs that passed parity. Three occurred with AGP at α = 1.25. D-AGP's error at α = 1.35 on block 27 included six incorrect payload symbols. All four count toward BLER. The verification replay is excluded from the measured run.

## Design

The extension uses 100 matched blocks at each of α = 1.25, 1.30 and 1.35. It continues the [independently timed local experiment](../posterior/README.md), which provided 100 blocks at each of 1.05, 1.10, 1.15 and 1.20. The seven-scale table excludes the separate Figure 14 pilot, the low-error study, the original extrinsic study and all replay tests.

For each α, index 0–99 and stream 481203, the generator encodes one block and creates one set of simulated CH-1 observations. All four methods receive that same set of observations. The code and calibration follow [posterior_run.py](../../../code/experiments/posterior_run.py) unchanged. The GF(256) LDPC matrix uses seed 0, N = 2,048 and M = 768. Each block comprises 16 words with 128 w41 symbols and 100 reads per word. AGP thresholds use separate calibration samples of 48 words per scale.

Each method gets its own cache and timer. Execution order rotates so each method runs in each of the four positions 25 times per scale. Every method starts with a uniform prior. The normalized product of the current inner likelihood (floored at 10⁻¹²) and the LDPC extrinsic distribution supplies posterior feedback. D-APP and D-AGP use the normalized geometric mean of that posterior and the previous feedback. The limit is 20 rounds of 20 LDPC iterations each.

The syndrome determines when to stop. BLER counts any final symbol error against the transmitted word, including a wrong codeword that passes parity. The undetected column counts these parity-valid errors. The at_limit column counts calls that reached round 20, including successes on that round.

## Timing and uncertainty

The total_s column sums timed decoder calls for a given method and group. This includes online preparation, candidate screening where applicable, APP, LDPC, parity checks, posterior updates, retries and failures. It excludes encoding, generating reads, offline calibration, worker warmup and writing results. Per-block mean times divide total_s by the block count. The timing of the parallel extension job includes setup, simulation and saving the results. Five processes worked concurrently, each running a single decoder at a time.

The two batches used the same host, compiled library and timer in separate sessions. The seven-scale summaries weight each scale equally. Results apply to this fixed matrix and simulated channel. System load and temperature can affect timing.

- Each numeric group gives a separate α. The previous group covers the first 400 blocks, extension covers the new 300 and all covers 700.
- Per-scale BLER bounds are exact pointwise two-sided 95% Clopper–Pearson intervals. The mixed-scale groups have different underlying error rates and show descriptive BLER without binomial bounds.
- Time and speedup intervals use 5,000 paired bootstrap samples stratified by α. Each draw uses the same block indices for all methods. A speedup above one favors the alternative. The reported speedup is baseline total time divided by alternative total time. The chart uses the corresponding mean-time bounds multiplied by 100.
- Rescued counts baseline failures corrected by the alternative. Lost counts the reverse. The BLER difference is alternative minus baseline. Two-sided exact McNemar tests use only discordant pairs, without multiplicity adjustment. They are exploratory.

## Rebuild from the project root

Use the [recorded environment and source hashes](../../../results/protocols/posterior_waterfall/protocol.json). The runner verifies and skips intact checkpoints. Existing study files are left unchanged. For a completely fresh timing session use a separate working copy without the extension's raw directory or timing files. The analysis requires the earlier audited posterior blocks and all 300 new checkpoints.

```sh
python3 -m posterior_waterfall.run
python3 -m posterior_waterfall.analyze
python3 -m posterior_waterfall.plot
python3 -m posterior_waterfall.verify
```

The runner uses the same five-worker configuration as the previous four scales. Plotting uses Pillow and the macOS Arial fonts. The validation checks the full set of paired keys, rotated order, shared first-round error counts and iteration counts within each family, stopping rules, timing ranges and agreement with the original four-scale summaries.
