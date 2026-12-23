> These are the original study notes. Run commands in the [restored experiment directory](../../../code/README.md).

> Historical extrinsic control. The active [posterior experiments](../posterior_suite/README.md) use the same blocks with all four methods. The old CSVs and plots here remain unchanged.

# Figure 14 local reproduction attempt

The target is the r = 100 series in Kaneko and Shibata, IEEE Access 14 (2026), DOI 10.1109/ACCESS.2026.3672396. The data in paper.csv come from the vector paths on page 11 of the published PDF, calibrated against the log grid and cross-checked on page 10 against Figure 13. They approximate the published graph. The authors' underlying trial counts were unavailable.

This fixed-size pilot uses 100 independent blocks at each of five points. The paper stopped after 100 block errors at each point. At the lowest plotted BLER, achieving that target would require about 1.9 million blocks on average if the local BLER equaled the published BLER. Intervals are pointwise two-sided 95% Clopper–Pearson intervals for the local proportion only. When no errors are observed the triangle indicates the upper endpoint. No pseudocount is used.

The local run uses CH-1, w41, N = 2048 GF(256) symbols, M = 768, K = 1280, 16 inner words of length 128 and 100 reads per word. Full APP uses all 256 candidates and undamped LDPC extrinsic feedback. There are at most 20 rounds of up to 20 FFT-SPA iterations with a parity check every iteration. Any discrepancy from the transmitted codeword counts as an error. The matrix has column weight two and check degrees five and six. The matrix uses NumPy seed zero and trials use separate streams seeded with [0, alpha times 100, block index]. The earlier four-decoder experiment used matrix seed one. A shared seed value does not establish that the paper used the same random matrix, channel realizations, numerical floors or feedback convention.

## Reproduce from the project root on Apple silicon

Use Python 3.12 with NumPy and Pillow, plus pypdf for optional re-extraction. The plot uses macOS Arial fonts. The trial script resumes from trials.csv. Use a fresh copy without that file for a new run. Results are keyed by alpha and index, so row order may vary.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sh build.sh
PYTHONPATH=. python3 audit/legacy/figure14_run.py 100
# For the original plot, first copy audit/legacy/fig14/compare.py into a separate copy of fig14/.
python3 fig14_replay.py
```

The optional fig14/extract.py reads the local published PDF in Downloads/for_hs. The included paper.csv suffices for plotting. The replay checks the earliest failed block by index at alpha 1.10 using the same input prior in both decoders at each of the first two rounds. It does not compare complete independent trajectories.
