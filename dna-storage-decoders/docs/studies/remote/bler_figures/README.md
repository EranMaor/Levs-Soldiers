> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Full APP, AGP and GD-64 at 100 reads

The figures use fresh, paired simulation results, with independent samples across error scales. No points were digitized or fitted. The four-panel PDF gives the main plots and an interval page. Each panel is also supplied separately as a PDF and a PNG. Raw data and commands are included.

## How to reproduce

From this folder use Python 3.12 with NumPy, SciPy, pandas and Matplotlib. The numerical libraries use one thread per worker. Run the commands in order.

    python run.py 6
    python depth.py
    python figures.py
    python verify.py

The first command resumes from completed raw JSON files. For an independent replay use a fresh directory with just the Python files. Keep the same simulator and configuration when resuming. The plotting labels and uncertainty discussion assume six units per cell. A larger study needs revised annotations. Each JSON file records the seed, AGP cutoffs, execution order and round-level components. blocks.csv and summary.csv describe the coded experiment. word_times.csv and depth_summary.csv describe the separate inner-only benchmark. Timings vary with machine load.

## Design and limits

Based on the axes in Kaneko and Shibata, IEEE Access 14 (2026), Figures 11 and 13–14, DOI 10.1109/ACCESS.2026.3672396. CH-1 scales insertion, deletion and substitution probabilities together. All three methods see identical observations per block, using the original 256-symbol w41 alphabet, 16 inner words of length 128, and the same rate-0.625 GF(256) LDPC code with column weight two, N=2048, M=768 and code seed 1. There is no oracle alignment. GD-64 averages the four recipes in each of 64 groups for drift and restores 256 outputs. AGP uses independent 48-word calibration per condition with a 3% target exclusion rate and a 1% uniform tail. See study.py and tune.py for the exact model.

First-round BLER is the fraction of blocks with any wrong symbol after one APP pass and up to 20 FFT-SPA iterations. Final BLER checks the exact transmitted codeword when the syndrome passes or four rounds have elapsed. The reference paper allowed 20 rounds and collected 100 errors per operating point. The present pilot has six blocks per condition, enough for coarse comparisons only. Exact binomial intervals are pointwise, with no multiple-comparison correction. A zero count cannot establish a rare-error guarantee. Markers are horizontally separated, while all lines use the actual x coordinates.

With a failed syndrome, an approximate decoder restarts with full APP using uniform priors. Full APP itself continues with LDPC feedback. Consequently the restart path equals the first up to three rounds of that block's full run. The benchmark reuses this deterministic trajectory and charges all its measured seconds to each restarted method. The total is a sum of timed stages and excludes synthesis, offline calibration, setup, validation and logging. Shared fallback makes final outcomes strongly correlated. Check first-round failures to interpret differences. Four blocks may run concurrently. Within a block the three methods run sequentially and all six orders occur once per condition. The read-depth benchmark runs separately, excluding LDPC and including online AGP selection. Every depth uses six paired words with a separate warmup.
