> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Adaptive distance pruning on CH-1

Use NumPy and pandas. Run in this directory. The commands overwrite the CSV outputs.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -B tune.py
    python -B run.py
    python -B summarize.py

## Selection

At each alpha, simulate 48 independent training words and 24 validation words with 100 reads each. Use the original 256 w41 recipes transformed through the substitution matrix. The decoder only sees reads, length and known channel parameters. Raise each conditional origin weight to a power and normalize each observed column. Power below 1 spreads weight farther into the neighborhood. The underlying length-conditioned drift model already depends on alpha.

For each observed length, let W be the origin weights, C the observed base counts, m the number of reads at this length and b the alphabet mean. Sum G = m W Wᵀ and R = W(C−m b) over lengths. With M = (G + λI)⁻¹, the centered estimate is z = M R and the local response h is the diagonal of M G.

Compare three distance scores, keeping smaller scores and always retaining the nearest candidate.

* radius uses squared Euclidean distance to the clipped and normalized estimate b + z.
* scaled uses d = ||z − h(x−b)||² / (2 v h(1−h)), with x the observed-space recipe and v the mean coordinate variance of the alphabet.
* density uses d + log sum over recipes of exp(−d). A fixed cutoff thus changes the distance radius at each position. These normalized weights are a Gaussian approximation, not calibrated APPs.

For each of 60 configurations per alpha, use the 97th percentile of the training true scores as threshold. Select the smallest training mean list. The validation results are diagnostic only. The matched budget columns use an independent cutoff derived from the training score quantile 96/256. Grid thresholds for radius are squared distances. Hyperparameters optimize shortlist size under a training exclusion target, not end-to-end time.

## Coded evaluation

Use three independent fresh GF(256) codewords per alpha, seed 1 code, N=2048, K=1280, dv=2, 16 inner words each. Rotate method order. Full uses all 256 recipes. Fixed uses the earlier Euclidean 128-nearest rule (λ=2). Adaptive uses chosen.csv. Both pruned methods restrict all APP passes then reserve 1% total mass uniformly for omitted recipes when any are omitted. LDPC gets 20 iterations per round. Failed pruned syndromes trigger a uniform full restart, with subsequent full rounds using LDPC feedback, maximum four rounds total. Final correctness compares all symbols with ground truth. Recovered exclusions are measured after the first LDPC attempt.

Times include online preprocessing, APP, GF(256) LDPC and any retries. Exclude offline calibration, channel table construction, encoding, simulation and result logging. One timing per method per block. Summaries divide summed baseline by summed method time. Percentiles are averaged across blocks. Small sample and machine load limit precision. Results do not establish BLER equivalence.
