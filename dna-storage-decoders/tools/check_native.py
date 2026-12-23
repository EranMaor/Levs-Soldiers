"""Cross-check the readable components against an assembled macOS study."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
work = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "work"
if not (work / "kernels.so").exists():
    raise SystemExit("Prepare a macOS work directory with native kernels first.")
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(work))

from readable.agp import calibrate, prune, restore_tail
from readable.block import app_likelihoods, sample_block
from readable.channel import channel_1
from readable.ldpc_gf256 import ldpc_decode
from fig14_all.depth import install, sample
import fast


def check():
    install()
    r, a, i = 50, 90, 0
    code, config, sent, words = sample(r, a, i)
    channel = channel_1(a/100, 128)
    rng = np.random.default_rng([481203, a, i, r])
    actual, received = sample_block(code, channel, 128, r, rng)
    np.testing.assert_array_equal(actual, sent)
    for group, reference in zip(received, words):
        for read, y in zip(group, reference):
            np.testing.assert_array_equal(read, y)
    screen = calibrate(channel, 128, r, a/100)
    np.testing.assert_allclose(screen.cutoff, config[2]["agp"], atol=1e-10, rtol=0)
    print("Matched encoded block, 800 received reads and cutoff.", flush=True)
    # Use a nonuniform feedback distribution so accidentally counting the
    # incoming prior twice cannot pass the comparison.
    prior = rng.random((128, 256))
    prior /= prior.sum(axis=1, keepdims=True)
    for mode in ("full", "agp"):
        likelihood, expected_prior, *_ = fast.inner(words[:1], config, mode, prior)
        incoming = prior
        if mode == "agp":
            incoming = prune(screen.score_block(words[:1]), prior, screen.cutoff)
        np.testing.assert_array_equal(incoming > 0, expected_prior > 0)
        np.testing.assert_allclose(incoming, expected_prior, atol=1e-12)
        result = app_likelihoods(words[:1], channel, incoming)
        if mode == "agp":
            result = restore_tail(result, incoming)
        np.testing.assert_allclose(result, likelihood, rtol=0, atol=1e-10)
        np.testing.assert_array_equal(result.argmax(1), likelihood.argmax(1))
        print(mode, "max probability difference", abs(result-likelihood).max(), flush=True)

    gamma, *_ = fast.inner(words, config, "full")
    y, ok, it, ext = fast.decode(code, gamma, 3)
    guess, parity, count, readable_ext = ldpc_decode(code, gamma, 3)
    np.testing.assert_array_equal(y, guess)
    if (ok, it) != (parity, count):
        raise AssertionError("Different LDPC stopping decisions")
    np.testing.assert_allclose(ext, readable_ext, atol=1e-9, rtol=1e-8)
    print("LDPC max extrinsic difference", abs(ext-readable_ext).max())


if __name__ == "__main__":
    check()
