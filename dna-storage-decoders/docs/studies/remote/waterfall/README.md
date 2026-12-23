> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Paired CH-1 waterfall test

Use sweep.py for the 20-round study. The older Python modules, including run.py and study.py, supply the reference code, channel model, calibration and damping functions. Their standalone drivers describe earlier experiments.

## Reproduce the plots

Run in the unpacked directory with Python 3.12 and the packages listed in requirements.txt. Plotting and reanalysis require no compiler.

    python -m pip install -r requirements.txt
    python analyze.py
    python figures.py

The analysis requires all expected trials. It checks seed and block identifiers, decoder limits, stopping, timing sums and shared initial results. See results/summary.csv for point estimates and intervals, paired.csv for paired effects, blocks.csv for decoder outcomes, rounds.csv for trajectories, and raw/ for individual checkpoints. Full, Damped and AGP mean full APP, damped full APP and D-AGP, respectively. The plotted speed measure is seconds per entire LDPC block.

## Reproduce the simulation

The C++ build targets Linux x86-64 with AVX-512, glibc libmvec and a C++17 compiler. See environment.txt for the measured machine and CPU quota. The native library is specialized for this experiment. Use only these dimensions, code layout, drift range, alphabet and input formats. Build locally before running. Use a fresh copy of this directory with raw/ and results/ set aside for an independent rerun. Existing JSON checkpoints are skipped.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    bash build.sh
    python -B sweep.py --workers 4 --count 200
    python analyze.py --count 200
    python figures.py

For a smoke test use --count 2 in both sweep and analysis in a separate directory. Run python progress.py to monitor checkpoints. Fast trials finish sooner, so avoid estimating performance from the first completed jobs. Run bench.py and replay.py separately to reproduce the validation CSVs. Timing varies across machines and with load.

## Protocol

* Each test uses a random information vector encoded with one fixed GF(256) LDPC code of length 2,048, 768 parity checks, variable degree two and seed 1. Each block has sixteen 128-symbol words and 100 reads per word. Use the original 256-entry W41 alphabet and bounded-drift CH-1 simulator. No alignment labels are supplied.
* Each error scale gets 200 independently seeded blocks. NumPy seeds are [7160453, round(100 alpha), block index]. Each decoder sees exactly the same received strings. The full decoders share the identical first round, charged in full to both. The execution order alternates. The initial grid spanned 1.05 through 1.30 in steps of 0.05. An exploratory extension to 1.35 was added after inspecting the first 20 pairs at 1.30. Sample sizes within each condition are fixed.
* Each round computes APP then up to 20 GF(256) FFT-SPA iterations. Stop at zero syndrome or after 20 rounds. A wrong codeword counts as a block error even if its syndrome is zero. The four-round comparison truncates the same trajectories at round four.
* Full APP passes LDPC extrinsic information back directly. Damped full APP and D-AGP normalize the entrywise geometric mean of the previous prior and the new extrinsic distribution, starting at uniform. D-AGP uses the inherited geometry scores and ridge parameter 4. Per scale, 48 independent calibration words set the 97th percentile of true-symbol scores. D-AGP rescores all recipes on retries with the damped prior and distributes 1% of mass uniformly over omitted symbols whenever pruning occurs. The known channel and offline calibration are assumptions.
* Timing sums online preparation including feedback and candidate selection, inner decoding, and LDPC across all attempts, including failures. Four single-threaded workers run independent trials. Measurements are elapsed stage times under that load. Channel generation, encoding, offline model setup, test assertions outside the timed stages, logging and plotting are excluded.
* Pointwise BLER intervals are two-sided 95% Clopper-Pearson. Zero failures in 200 trials gives an upper endpoint of 1.83%. This fixed design cannot resolve rare errors to the precision of collecting 100 failures per point. Paired speedup is the ratio of total decode times. Bootstrap intervals use 5,000 paired resamples within each scale. Pooled summaries weight the tested scales equally. Paired error tests use the exact two-sided binomial test on discordant blocks, without multiplicity correction. Goodput counts 10,240 payload bits per correct block.

## Implementation checks

kernels.cpp tiles leave-one-out products, precomputes emission values, runs the outbound calculation during the backward traversal and uses a vector logarithm. The LDPC check update uses the same Hadamard transform evaluated by butterflies, with fixed GF permutations and degree-two edge indexing. fast.py packs reads and caches geometry. No fast-math flag, reduced precision, new pruning rule or early exit was introduced.

benchmark.csv compares two rounds at alpha 1.15 on one block with identical incoming priors. Each pair checks masks, probability tolerances, hard decisions and LDPC iteration counts. It measures implementation speed, separately from comparing the three optimized methods. replay.csv compares six earlier blocks across all three methods with independent feedback for up to four rounds. Reordered floating-point operations can change trajectories. Agreement on these checks does not establish bitwise equivalence or guarantee identical outcomes on every 20-round trial.

## Observations from this run

Across 1,400 paired blocks the mean times were 9.418 s for full APP, 7.534 s for damped full APP and 3.137 s for D-AGP. D-AGP's ratio of total times against full APP was 3.00× (95% interval 2.89–3.12×) and against damped full APP was 2.40× (2.32–2.49×). The first round alone averaged 0.636 s for full APP and 0.624 s for D-AGP. Full APP averaged 13.60 rounds and D-AGP averaged 6.08. D-AGP used at most half of full APP time on 693 individual blocks.

The observed 50% BLER crossings lie between 1.15 and 1.20 for full APP, 1.20 and 1.25 for damped full APP and 1.30 and 1.35 for D-AGP. D-AGP had 506 failures at four rounds and 179 at twenty. Block 152 at alpha 1.35 passed the syndrome check with an incorrect D-AGP output in round 15 and counts as an error. Confirm generality with independent code seeds and more blocks near low error rates before extrapolating.
