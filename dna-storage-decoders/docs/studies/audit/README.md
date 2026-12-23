> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

# Correctness audit of the composite-symbol decoder

**Verdict.** The tested GF(256) arithmetic, systematic encoder, check updates and stopping logic passed independent checks. Use **extrinsic feedback** for the conventional sum-product baseline and **posterior probabilities** for hard decisions. Feeding the posterior back into the inner decoder is a useful separate experiment. The paper does not specify the return formula precisely enough to confirm its authors' implementation. Neither local sweep establishes an exact Figure 14 reproduction.

The only cross-platform outcome mismatch in the nine logged pairs available for replay was reproducibly sensitive to rounding. Preserve the original data, keep the two feedback conventions separate, and avoid mixing timings from different machines. This audit made no changes to the production decoders, the original trial data or the linked job.

## 1. What the paper specifies

Page numbers below refer to the published [Kaneko and Shibata article, IEEE Access 14, 39061–39072](https://doi.org/10.1109/ACCESS.2026.3672396). The local published PDF was inspected visually. The following conclusions concern CH-1 with 100 reads, 128 positions per word, the 256-entry alphabet and M = 768. They do not certify other channels or native-kernel dimensions.

| Paper | Local implementation and assessment |
|---|---|
| Eqs. 6–9 and Tables 1–2 | CH-1 uses insertion, deletion and substitution probabilities 0.017α, 0.040α and 0.043α. The limits are −ceil(256 p_del) and ceil(256 p_ins). An insertion duplicates a letter before independent substitutions. At a boundary the forbidden probability goes to staying. Stored matrix indexing is observed by written. Independent generation matched 1,200 reads over 12 scales, including 24 lower and 170 upper boundary visits. |
| Eqs. 10–12 and 45, Table 3 | The bijection produces 256 distinct recipes with weights (1,2,4,8)/15. These give the printed three-decimal values after rounding. Exact author weights and ordering are unconfirmed. |
| Eqs. 18–24, 27–29, Algorithm 1 | The optimized kernel forms forward and backward messages, excluding the current read when combining other reads. It projects through the recipe matrix and normalizes by common factors. Against the independent dense segmented implementation the maximum absolute difference was below 4.2 × 10⁻¹³ across the tested uniform and nonuniform cases. |
| Algorithm 1, line 15 vs. Eq. 9 | The printed tail sign is reversed. Eq. 9 gives received length = input length + final drift. Initializing with received minus input length is consistent. At α = 1.0 the opposite sign put 20 of 100 tail states outside the permitted range in the audit fixture. |
| Algorithm 1, lines 1–2, 9, 21, 29–33 | The printed leave-one-out lists omit the inbound prior introduced in lines 1–2. Including it when computing messages toward reads follows Eq. 18 and Fig. 5. Omitting it would leave no feedback path in Full APP. Outbound evidence excludes the current symbol's own prior. For seven scales, perturbing a single strictly positive Full APP prior left its own output unchanged while altering other positions. This property need not hold for AGP because its active set depends on the prior. |
| Section IV-D and Table 4 | N = 2,048, M = 768, K = 1,280, rate 5/8, 16 words, column degree two, random nonzero coefficients, up to 20 FFT-SPA iterations per round and 20 rounds, testing the syndrome after every LDPC iteration. The mean check degree is 4,096/768 = 5⅓, so exact regularity on both sides is impossible. Each tested matrix has 512 degree-five and 256 degree-six checks. The author's actual graph is unavailable. |
| Sections III-C and IV, Tables 4–5 | The experiment uses binary64. The paper reports seed zero. Local Figure 14 and posterior runs use matrix seed zero and distinct trial streams. The linked sweep and older small local benchmark use matrix seed one. The RNG, graph generator, cycle selection, coefficient ordering, floors and LDPC state-reset convention are not fully specified by the article. Table 5 gives 1.10 rounds at α = 0.90, while the local extrinsic pilot averaged 1.03. |
| Figure 14 and Table 4 footnote | The authors stop at 100 **errors** per point. The local pilots use 100 **blocks** per point. The linked sweep targets 200 blocks per point. These protocols have very different precision. The published timings used different hardware and threading. |
| AGP, damping and timing | These are project extensions. The geometric screen uses length-conditioned statistics, independent 48-word calibration and a 97th-percentile cutoff. It retains a maximizer, renormalizes retained priors and reserves 1% of the output mass for omitted symbols when there are any. Damping takes a normalized geometric mean with the preceding prior, initially uniform. The first-round calibration does not guarantee 97% retention later. |

Evidence files include [channel and prior tests](../../../results/evidence/audit/channel.log), [dense APP checks](../../../results/evidence/audit/app.log), [NumPy reference comparisons](../../../results/evidence/audit/reference.log) and [pruning checks](../../../results/evidence/audit/pruning.log).

## 2. Which probability belongs on which edge?

Write Lᵢ for the current inner-to-outer likelihood and C₁ᵢ, C₂ᵢ for the two check-to-variable messages at position i. The following operations are pointwise over 256 symbols and normalized separately at each position.

- The **return message** to the inner factor under sum-product is Eᵢ ∝ C₁ᵢ C₂ᵢ. It excludes the incoming message from the recipient.
- The **decision belief** is Bᵢ ∝ max(Lᵢ, 10⁻¹²) Eᵢ. LDPC uses argmax Bᵢ, then checks the syndrome. The floor is the local implementation's regularization.
- The **posterior-feedback experiment** sends Bᵢ back. It directly reintroduces Lᵢ into the next prior. This changes how neighboring symbols' drift messages are computed and can stabilize or reinforce an incorrect trajectory. It does not mean that every Full APP output is simply squared.
- Even extrinsic messages can become correlated with old evidence through cycles. Extrinsic denotes exclusion of the immediate incoming edge, not statistical independence.

This distinction follows Eq. 18 and Fig. 5 on p. 39065 when the outer LDPC checks and inner decoder form one factor graph. See also [Kschischang, Frey and Loeliger, The Sum-Product Algorithm](https://web-static-aws.seas.harvard.edu/courses/cs281/papers/frey2001factor.pdf). Section III-C calls the prior soft feedback. It does not explicitly specify the outer-to-inner update used to generate Figure 14. An experiment that fits the figure better cannot settle this question.

A discriminating unit test supplied only one nonuniform input likelihood. After one iteration the checks had no information to return at that position. Both matrices returned uniform extrinsics while the posterior retained the original likelihood. This demonstrates exactly what the two interfaces pass.

The [audited Figure 14 driver](../../../code/experiments/audit/legacy/figure14_run.py) and the linked sweep use extrinsics. The [posterior driver](../../../code/experiments/posterior_run.py) intentionally forms Bᵢ, as does the subsequent [combined local experiment](../posterior_suite/README.md). In both cases the [native decoder](../../../code/optimized/kernels.cpp) initializes check messages uniformly on each call. Gamma is floored at 10⁻¹² and check messages at 10⁻¹³. The LDPC API returns the check product. Treat both the floors and reinitialization as choices pending author confirmation.

## 3. Independent LDPC verification

- Polynomial multiplication with reduction by 0x11D matched all 65,536 table entries and all 255 nonzero inverses. The two cached matrices matched clean regenerations. Every variable connects to two distinct checks. The seed-zero and seed-one graphs contain three and four four-cycles respectively.
- Independent triangularization verified rank 768 for both parity submatrices. All 1,280 generator columns satisfied every check for each graph. Twelve random encodings per seed preserved the message and passed parity. A nonzero one-symbol mutation always produced two nonzero checks. Both decoders corrected the separate 80-symbol corruption fixture in three iterations and the clean case stopped in one.
- [Direct check summation](../../../code/optimized/audit/direct.cpp) uses polynomial field multiplication and ordinary sums over XOR outcomes. It uses no transform, GF lookup table, native edge pairing, prefix/suffix acceleration or inverse permutations. On two uneven synthetic input arrays, all hard decisions matched across three iterations. The maximum posterior difference was 8.89 × 10⁻¹⁶ or smaller. See [LDPC log](../../../results/evidence/audit/ldpc.log).
- On the linked seed-one α = 1.25 block 5, all 40,960 hard decisions in the first 20 LDPC iterations matched direct convolution. The worst absolute differences were 5.08 × 10⁻⁹ for extrinsics and 5.30 × 10⁻⁹ for posteriors. [Per-iteration log](../../../results/evidence/audit/real_ldpc.log) columns are iteration, max extrinsic difference, max posterior difference, decision disagreements and residual symbol count.
- The [five undetected AGP errors](../../../results/evidence/audit/undetected.log) were independently reconstructed. Each wrong word, transmitted word and their difference had zero syndrome under direct polynomial multiplication. The wrong words differed in 6–18 payload symbols. A parity-valid decode must still be compared with the transmitted block for BLER.

## 4. Inner-decoder limits and leakage checks

In the measured path, the encoder and simulator see the transmitted word. The decoder receives reads, the model, the parity graph and its own previous messages. The truth comparison populates diagnostics and BLER only. The stopping condition uses parity. Training and evaluation seeds differ. No hidden drift path is passed to inference. In [pruning.py](../../../code/experiments/audit/pruning.py), ordinary probability-space masks agreed with the log-space implementation at α = 1.05, 1.20 and 1.35 using uniform, extrinsic and posterior inputs. Fresh and cached outputs matched. The independent NumPy masked word outputs differed by at most 1.35 × 10⁻¹⁴.

**Agreement with the segmented schedule is different from exact joint inference.** The [toy enumeration](../../../code/experiments/audit/channel.py) explicitly sums all recipe pairs and feasible drift paths for two positions, four recipes and uniform priors with drift −1 to 1. One read agreed to roundoff. For the two one-letter reads [0] and [1], the largest difference between segmented probabilities and exact joint marginals was 0.05691. This is a counterexample to a general claim of exact joint inference for the tested schedule. It gives no error bound for the 100-read experiment.

As a check independent of LDPC, [inner_mi.py](../../../code/experiments/audit/inner_mi.py) ran 2,048 random words per scale. The empirical mutual information of transmitted symbols and hard decisions was 5.819, 5.565 and 5.081 bits at α = 1.00, 1.10 and 1.20. The published Figure 10 right-hand series reads approximately 5.780, 5.487 and 5.016 bits. These [measurements](../../../results/tables/audit/mi.csv) pool positions and have finite-sample bias. Eq. 47 averages position-specific information, so this is a scale check only.

## 5. Matched feedback experiment and data integrity

The [paired audit](../../../results/tables/audit/paired.csv) replayed indices 0–11 at each of four scales from the local posterior run. These 48 blocks are an audit subset of existing observations. The two arms of each decoder share the first round. The comparison keeps all other settings fixed. The results are descriptive and should not be added to the original sample size.

| Method | Extrinsic failures / 48 | Posterior failures / 48 | Rescued | Newly lost | Mean rounds E → B |
|---|---:|---:|---:|---:|---:|
| Full APP | 19 | 0 | 19 | 0 | 8.63 → 1.71 |
| D-APP | 5 | 0 | 5 | 0 | 4.42 → 1.63 |
| AGP | 7 | 5 | 3 | 1 | 5.71 → 3.92 |
| D-AGP | 1 | 0 | 1 | 0 | 2.40 → 1.81 |

All 192 posterior endpoints matched the saved symbol-error counts, parity flags, round counts and LDPC iteration totals. All 384 branches matched their recorded first-round counts. [Record validation](../../../results/evidence/audit/records.log) also checked the original 500 pilot blocks, 82 retry records and 1,600 local posterior results. The pilot had 51 extrinsic failures. The earlier saved replay recovered all 51 with posterior feedback. Success on these selected cases alone would overstate the evidence. The complete local posterior run still has 6 Full APP, 3 D-APP, 31 AGP and 1 D-AGP errors in 400 trials each.

The local speedups apply to that specific protocol, with five concurrent workers, per-call elapsed time and independent decoder caches. The linked sweep shared its two Full APP first rounds and charged their cost to each. The local posterior timer includes wrapper validation and a first-round comparison with truth. The linked clock sums selected online stages. Absolute times should stay separate.

### Figure 14 check for Full APP

Each local percentage below uses 100 blocks. The pilot and later sweep used different random streams. At the two overlapping points, both local samples happened to have zero posterior errors. Approximate published values are from the [digitized curve](../../../results/tables/fig14/paper.csv), cross-checked against Figure 13.

| α | Paper | Local extrinsic pilot | Local posterior | Exact 95% interval for posterior |
|---:|---:|---:|---:|---:|
| 0.90 | 0.0052% | 0% | 0% | 0–3.62% |
| 0.95 | 0.034% | 0% | 0% | 0–3.62% |
| 1.00 | 0.142% | 4% | 0% | 0–3.62% |
| 1.05 | 0.572% | 9% | 0% | 0–3.62% |
| 1.10 | 2.182% | 38% | 0% | 0–3.62% |
| 1.15 | 6.457% | — | 0% | 0–3.62% |
| 1.20 | 17.395% | — | 6% | 2.23–12.60% |

The local extrinsic pilot is high at 1.00–1.10. The later posterior result is low at 1.15 and 1.20. The intervals are pointwise for local estimates only. The published values have their own sampling uncertainty. Neither curve identifies the authors' return rule.

## 6. Linked run, reuse and numerical stability

**Subsequent update.** The [final linked report](../paper/README.md) confirms completion of 1,400 matched blocks. The 616-block count below records the earlier state at the time of the audit.

The read-only thread record shows a seed-one sweep with seeds [7160453, 100α, index], 200 blocks per scale from 1.05 through 1.35. Its labels Full, Damped and AGP denote **Full APP, D-APP and D-AGP with extrinsic feedback**. The last label does not mean undamped AGP. It has no fourth arm. Its final visible progress report showed 616 completed pairs. The later command had failed status with exit code −1 and no diagnostic output. This is not a filesystem inventory or proof that the job is still running. No remote actions were taken.

The [nine visible block records](../../../results/evidence/audit/linked.txt) provided 27 round-count and failure comparisons. [Local replay](../../../results/evidence/audit/linked.log) matched 26. At α = 1.25, index 5, damped Full APP failed after 20 rounds remotely but succeeded in 11 locally. In [controlled local tests](../../../results/tables/audit/sensitivity.csv), perturbing only the initial likelihood array one representable number up or down (maximum absolute change 1.11 × 10⁻¹⁶) caused failure in both cases. Compiling with floating-point contraction enabled also caused failure. The first-round hard-error count stayed at 1,190 in all four variants. This demonstrates sensitivity without establishing the precise cause on the other host. These nine records are a convenience sample, not a platform disagreement-rate estimate.

**Reuse decision.** Preserve all complete checkpoints as extrinsic results and retain the posterior dataset as a distinct experiment. No tested LDPC arithmetic defect warrants deleting or replacing either. For any future same-protocol recovery, validate the matrix, software, seed, dimensions, completed method set and per-round stopping before skipping a checkpoint. A feedback change leaves a first-round stop unchanged, including a wrong parity-valid output. For longer trajectories, the linked JSON summaries omit the full probability arrays. Regenerate the first round from its seed on the same build and replay from the feedback change. A matrix, channel or alphabet change generally requires regeneration from encoding. Do not copy later-round outcomes or mix times from different builds.

## 7. Reproducibility

[Manifest](../../../results/protocols/audit/manifest.json) records versions and digests of source files, cached matrices, native binary and original data. From the project root on macOS arm64, use Python 3.12 with NumPy 2.3.5 and Apple Clang. Run `PY=/absolute/path/to/python3 bash audit/run.sh`. The script writes audit results locally, compiling the two test libraries. It uses the existing native library when present. In a fresh workspace build it with `sh build.sh`. The linked check only reads copied log lines. No network or remote invocation is required. Production inputs and CSVs remain unchanged.
