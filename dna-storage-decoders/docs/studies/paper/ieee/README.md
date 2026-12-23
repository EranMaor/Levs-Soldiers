> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# D-AGP manuscript and replication tables

The manuscript uses the IEEEtran conference class in two-column mode, with a single-column pointwise appendix. The anonymous byline is intentional. The PDF is a research draft. The included data support reanalysis of the measured results. They do not constitute an independent implementation of the decoder.

## Compile

Open main.tex in Overleaf or use a current TeX Live installation with IEEEtran, newtx, microtype, csquotes, booktabs, cite, balance and hyperref. All required figures, appendix rows and bibliography entries are included. No Python step is required to compile the manuscript.

    pdflatex -interaction=nonstopmode -halt-on-error main.tex
    pdflatex -interaction=nonstopmode -halt-on-error main.tex

## Recompute

The scripts were tested on Python 3.12 with NumPy and ReportLab. Run these commands in this directory to regenerate the summary tables, matched comparisons, four vector figures and pointwise table. The narrative and the small tables in main.tex are edited by hand. Compile again after regenerating the figures.

    python3 analyze.py
    python3 figures.py
    python3 verify.py

## Data dictionary

- data/posterior.csv has 28,112 decoder records on 7,608 distinct simulated inputs. Within a cohort, depth, alpha and index identify the input. The same input is used across the methods in that cohort. The main group includes the 5,900 unique inputs of the appendix. The independent group contributes 1,160 fresh inputs and two methods. The low-pilot and grid-pilot groups contribute 48 and 500 distinct inputs respectively.
- The low-pilot run used matrix seed 1 and trial prefix 739856. The grid-pilot run used seed 0 and prefix 0. The main and independent groups used matrix seed 0 and prefix 481203. Indices in the independent group start at 100. Random streams used NumPy default_rng with [prefix, 100 alpha, index] at 100 reads and appended r below 100 reads. Calibration was generated separately with [70311, r, 100 alpha].
- Each posterior row reports total decoder seconds, outer rounds, total LDPC iterations, wrong symbols and the final parity outcome. A positive wrong-symbol count is a failed block even when parity is 1. Time excludes offline calibration, channel generation and disk I/O. On the lower-depth main grid, the shared first pass was charged in full to each branch. The independent check used fresh timers per method.
- data/totals.csv and data/paired.csv are generated from the posterior records. Groups overlap. The depth grid uses 4,600 inputs. The waterfall shares 400 inputs with this grid, and low100 shares 300. The main union contains 5,900 inputs. The paired columns rescued and lost use D-APP as comparator and D-AGP as the evaluated algorithm. Speedup is the ratio of total seconds, D-APP divided by D-AGP. Delta is D-AGP BLER minus D-APP BLER. The bootstrap resamples indices within each depth and scale. Degenerate error-difference intervals in all-success samples are not bounds on rare failure probabilities.
- data/stages.csv contains per-input measurements for the two damped decoders at 50 through 90 reads. First-pass and retry times partition the total. The individual stage timers omit small call and verification overheads. data/depth_checks.csv gives numerical comparison results against NumPy.
- data/reference.csv contains coordinates digitized from the vector plot in Kaneko and Shibata, IEEE Access, 2026, Fig. 14, DOI 10.1109/ACCESS.2026.3672396. BLER in this file is a fraction. The appendix expresses it as a percentage. These values are reference points for Full APP only.
- data/waterfall_paired.csv includes the original local pairwise analysis for all four decoders. Recomputing intervals with a different resampling seed can change the last digits. data/feedback_audit.csv is a paired subset of the same waterfall, and data/low_extrinsic.csv is the earlier low-error benchmark.
- data/original_summary.csv, data/original_stages.csv and data/original_paired.csv are historical aggregate observations from the 1,400-block extrinsic study. The source label AGP in original_summary.csv means the damped method. Use the method column, which already resolves the label. These files retain the precision of the archived report. Historical timing intervals were imported. Raw historical block logs were unavailable. No block records were inferred from these summaries. data/pilot.md summarizes the separate four-round development studies.

The published reference, historical study and local simulation have different protocols. The archived results are not evidence of performance on physical storage devices.
