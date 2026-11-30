"""Symbol bits, and a soft call into the pip package `ldpc`.

The inner APP returns a distribution over symbols. This file turns that
distribution into one probability per bit, then hands those probabilities to
BpDecoder. The bit width is the next power of two at or above the alphabet
size: 256 symbols use 8 bits, 100 symbols use 7. The spare integers in that
range are padding and have probability 0.
"""
from __future__ import annotations

import numpy as np
from ldpc import BpDecoder


def bits_for_alphabet(alphabet_size):
    """Bits needed to name one symbol: ceil(log2 of the alphabet size)."""
    alphabet_size = int(alphabet_size)
    if alphabet_size < 2:
        raise ValueError(f"alphabet size must be at least 2, got {alphabet_size}")
    return (alphabet_size - 1).bit_length()


def symbols_to_bits(symbols, alphabet_size):
    """Symbol indices to bits. Returns shape (N, n_bits), least significant bit first."""
    symbols = np.asarray(symbols).ravel()
    if np.any((symbols < 0) | (symbols >= alphabet_size)):
        raise ValueError(f"symbol index outside 0..{alphabet_size - 1}")
    shifts = np.arange(bits_for_alphabet(alphabet_size))
    return ((symbols[:, None] >> shifts) & 1).astype(np.uint8)


def bits_to_symbols(bits):
    """Inverse of symbols_to_bits. `bits` has shape (N, n_bits).

    When the alphabet is not a power of two, a decoded index can fall in the
    padding range, at or above the alphabet size.
    """
    bits = np.asarray(bits)
    if bits.ndim != 2:
        raise ValueError("bits must have shape (N, n_bits)")
    shifts = np.arange(bits.shape[1])
    return (bits.astype(np.uint32) << shifts).sum(axis=1).astype(np.int32)


def bit_posteriors(gamma):
    """P(bit = 1) from a symbol posterior.

    gamma : (N, alphabet), unnormalised is fine (represent probability of each symbol given the reads)
    returns (N, n_bits), same bit order as symbols_to_bits
    """
    gamma = np.asarray(gamma, dtype=float)
    if gamma.ndim != 2:
        raise ValueError("gamma must have shape (N, alphabet)")
    totals = gamma.sum(axis=1, keepdims=True)
    if np.any(totals <= 0):
        raise ValueError("a row of gamma has no mass")
    n_bits = bits_for_alphabet(gamma.shape[1])
    width = 1 << n_bits
    if gamma.shape[1] < width:
        gamma = np.pad(gamma, ((0, 0), (0, width - gamma.shape[1])))
        totals = gamma.sum(axis=1, keepdims=True)
    gamma = np.maximum(gamma, 0.0) / totals
    shifts = np.arange(n_bits)
    bit_is_one = ((np.arange(width)[:, None] >> shifts) & 1).astype(float)
    return gamma @ bit_is_one


def soft_decode(parity_check, bit_probability, max_iter=20):
    """Soft-decode one binary block with the library's belief propagation.

    bit_probability : P(bit = 1) for each code bit, length equal to the number
    of columns of parity_check. The library stores a soft bit as a hard
    decision plus the probability that decision is wrong.

    Returns (decoded_bits, converged, error_llr). error_llr is
    log P(hard bit correct) / P(hard bit wrong). Positive means the hard bit
    is probably right.
    """
    p1 = np.clip(np.asarray(bit_probability, dtype=float).ravel(), 1e-12, 1.0 - 1e-12)
    hard = (p1 >= 0.5).astype(np.uint8)
    p_error = np.clip(np.where(hard, 1.0 - p1, p1), 1e-12, 0.5)
    decoder = BpDecoder(
        parity_check,
        error_channel=p_error,
        max_iter=int(max_iter),
        bp_method="product_sum",
        input_vector_type="received_vector",
    )
    decoded = np.asarray(decoder.decode(hard), dtype=np.uint8)
    error_llr = np.array(decoder.log_prob_ratios, dtype=float)
    # All-zero hard input returns before the library writes its LLRs.
    if not np.any(hard):
        error_llr = np.log((1.0 - p_error) / p_error)
    return decoded, bool(decoder.converge), error_llr
