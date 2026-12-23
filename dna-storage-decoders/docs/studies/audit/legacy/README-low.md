> These are the original study notes. Run commands in the [restored experiment directory](../../../../code/README.md).

# Low-error decoder benchmark on Apple silicon

The source combines the local Levs-Soldiers channel, alphabet and GF(256) implementation (old_ldpc.py renamed ldpc_gf256.py) with the optimized decoder and calibration code recovered from the linked research chat. The Mac port uses Clang vectors and Accelerate vvlog in place of AVX-512 and libmvec. The feedback normalizer uses NumPy logaddexp.reduce.

Run with Python 3.12 and NumPy on macOS with Apple command line tools. Rerunning overwrites the two CSV files.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sh build.sh
python3 verify.py
python3 benchmark.py
python3 summarize.py
```

The experiment uses CH-1, 100 reads per word, 16 words of 128 composite symbols, w41 and a GF(256) LDPC code of length 2048 with 768 checks and seed 1. Each of four error scales has 12 independent paired blocks. The generator seed is [739856, 100*alpha, block index]. Independent calibration uses 48 words per scale and the 97th percentile of true-symbol scores. Warmup block 99 is excluded.

Each decoder starts with a fresh cache. Order rotates across blocks. Feedback damping uses weight 0.5 starting in round two. Each block allows 20 rounds with up to 20 LDPC iterations each. The timer adds online preparation, inner decoding, LDPC including syndrome checks, and feedback updates. It excludes offline setup, calibration, simulation, validation and file I/O. The error indicator is any mismatch against the transmitted codeword, including an undetected parity-valid error.
