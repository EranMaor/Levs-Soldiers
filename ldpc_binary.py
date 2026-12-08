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
from ldpc.code_util import compute_code_dimension, construct_generator_matrix
from ldpc.codes import random_binary_code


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

    gamma : (N, alphabet), unnormalised is fine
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


def make_starter_code(n_bits=512, n_checks=384, row_weight=12, seed=1, alphabet_size=256):
    """64 symbols, 512 bits, 384 checks, from ldpc.codes.random_binary_code.

    512 bits is half of one paper inner word, so a block stays small. At 50
    reads the inner APP is still wrong on about one bit in eight, and none of
    the library draws repaired that reliably. At 100 reads the same matrix
    does: 384 checks leave 128 information bits, and row weight 12 puts every
    bit on at least one check.
    """
    bits = bits_for_alphabet(alphabet_size)
    if n_bits % bits:
        raise ValueError(f"n_bits={n_bits} is not a multiple of {bits} bits per symbol")
    if n_checks >= n_bits:
        raise ValueError("n_checks must be smaller than n_bits")
    parity_check = None
    column_sums = None
    used_seed = int(seed)
    for attempt in range(30):
        used_seed = int(seed) + attempt
        candidate = random_binary_code(n_checks, n_bits, row_weight, seed=used_seed)
        column_sums = np.asarray(candidate.sum(axis=0)).ravel()
        if np.all(column_sums > 0):
            parity_check = candidate
            break
    if parity_check is None:
        raise RuntimeError("library matrix left an unchecked bit for every seed tried")
    k_bits = int(compute_code_dimension(parity_check))
    generator = construct_generator_matrix(parity_check)
    return {
        "H": parity_check,
        "G": generator,
        "K": k_bits,
        "n_bits": int(n_bits),
        "n_checks": int(n_checks),
        "n_symbols": n_bits // bits,
        "alphabet_size": int(alphabet_size),
        "seed": used_seed,
        "column_weight": column_sums.astype(int),
    }


def encode_symbols(code, info):
    """Encode K information bits into symbol indices, one symbol per 8 bits."""
    info = np.asarray(info, dtype=np.uint8).ravel() & 1
    if info.size != int(code["K"]):
        raise ValueError(f"expected {int(code['K'])} info bits, got {info.size}")
    codeword = np.asarray(code["G"].T @ info).ravel() % 2
    bits = bits_for_alphabet(code["alphabet_size"])
    return bits_to_symbols(codeword.reshape(code["n_symbols"], bits).astype(np.uint8))


def _symbol_prior_from_bits(bit_probability, alphabet_size):
    """Independent-bit prior over symbols. bit_probability has shape (N, n_bits)."""
    bit_probability = np.clip(np.asarray(bit_probability, dtype=float), 1e-12, 1.0 - 1e-12)
    _n_symbols, n_bits = bit_probability.shape
    width = 1 << n_bits
    masks = ((np.arange(width)[:, None] >> np.arange(n_bits)) & 1).astype(float)
    log_p1 = np.log(bit_probability)
    log_p0 = np.log(1.0 - bit_probability)
    log_prior = (1.0 - masks) @ log_p0.T + masks @ log_p1.T
    log_prior = log_prior[:alphabet_size]
    log_prior -= log_prior.max(axis=0, keepdims=True)
    prior = np.exp(log_prior)
    prior /= prior.sum(axis=0, keepdims=True)
    return prior.T


def _extrinsic_bit_probability(bit_probability, error_llr):
    """P(bit = 1) from the code, with the channel contribution taken out.

    error_llr is log P(hard bit right) / P(hard bit wrong), including the
    channel. Subtracting the channel leaves what the checks added. That is
    the message handed back to the inner APP.
    """
    p1 = np.clip(np.asarray(bit_probability, dtype=float).ravel(), 1e-12, 1.0 - 1e-12)
    hard = (p1 >= 0.5).astype(float)
    p_error = np.clip(np.where(hard == 1.0, 1.0 - p1, p1), 1e-12, 0.5)
    channel_llr = np.log((1.0 - p_error) / p_error)
    code_llr = (1.0 - 2.0 * hard) * (np.asarray(error_llr, dtype=float) - channel_llr)
    code_llr = np.clip(code_llr, -40.0, 40.0)
    return (1.0 / (1.0 + np.exp(code_llr))).reshape(bit_probability.shape)


def starter_block(code, alpha=0.2, r=100, max_iter=20, max_rounds=8, word_len=None, rng=None):
    """One block: encode, synthesize, channel, then repeat inner APP and binary decode.

    The block is split into inner words of word_len symbols. Each word goes
    through the channel on its own, so the drift window stays the size of one
    word. One binary code covers every word. Each round, the binary decoder's
    extrinsic bit probabilities are turned back into a symbol prior and given
    to app_calc. Stops when the checks are satisfied or after max_rounds rounds.
    """
    from app_calc import app_calc
    from channel_sim import Channel, channel_params
    from composite_alphabet import composite_encode, create_alphabet, get_weights

    if rng is None:
        rng = np.random.default_rng()
    alphabet_size = int(code["alphabet_size"])
    n_symbols = int(code["n_symbols"])
    if word_len is None:
        word_len = n_symbols
    word_len = int(word_len)
    if word_len < 1 or n_symbols % word_len:
        raise ValueError(f"word_len={word_len} does not divide {n_symbols} symbols")
    theta = create_alphabet(get_weights("w41"))
    if len(theta) != alphabet_size:
        raise ValueError(f"w41 has {len(theta)} symbols, code was built for {alphabet_size}")

    info = rng.integers(0, 2, size=int(code["K"]), dtype=np.uint8)
    symbols = encode_symbols(code, info)
    cp = channel_params(1, float(alpha), word_len)
    channel = Channel(cp["p_ins"], cp["p_del"], cp["Dmin"], cp["Dmax"], cp["p_sub"])
    received = []
    for w in range(n_symbols // word_len):
        chunk = symbols[w * word_len:(w + 1) * word_len]
        strands = composite_encode(theta, chunk, r, rng=rng)
        received.append(channel.simulate(strands))
    prior = np.full((n_symbols, alphabet_size), 1.0 / alphabet_size)
    n_bits = bits_for_alphabet(alphabet_size)
    decoded = np.zeros(n_symbols * n_bits, dtype=np.uint8)
    converged = False
    rounds = 0
    for rounds in range(1, int(max_rounds) + 1):
        gamma = []
        for w, reads in enumerate(received):
            gamma.append(app_calc(
                reads, theta, prior[w * word_len:(w + 1) * word_len],
                cp["p_ins"], cp["p_del"], cp["Dmin"], cp["Dmax"], cp["p_sub"],
            ))
        gamma = np.vstack(gamma)
        channel_bits = bit_posteriors(gamma)
        decoded, converged, error_llr = soft_decode(
            code["H"], channel_bits.ravel(), max_iter=max_iter
        )
        if converged:
            break
        extrinsic = _extrinsic_bit_probability(channel_bits, error_llr)
        prior = _symbol_prior_from_bits(extrinsic, alphabet_size)
    sent = symbols_to_bits(symbols, alphabet_size).ravel()
    return {
        "err": not np.array_equal(decoded, sent),
        "converged": converged,
        "bit_errors": int(np.count_nonzero(decoded != sent)),
        "rounds": rounds,
        "alpha": float(alpha),
        "r": int(r),
    }


def plot_starter(
    alphas=(0.0, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6),
    blocks=16,
    depths=(50, 100),
    path="results/starter_bler.png",
):
    """Block error rate versus alpha, for two sequencing depths. Saves a png.

    The alphas cover the drop from clean decoding to failure at 100 reads.
    The axis is linear: with this many blocks a log axis hides the zeros
    and turns the figure into a couple of spikes.
    """
    from pathlib import Path
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    code = make_starter_code()
    rng = np.random.default_rng(0)
    print(
        f"code: {code['n_bits']} bits, {code['n_checks']} checks, "
        f"K={code['K']}, {code['n_symbols']} symbols, {blocks} blocks each"
    )
    curves = {}
    for r in depths:
        rates = []
        for alpha in alphas:
            errors = 0
            for _ in range(blocks):
                errors += int(starter_block(code, alpha=alpha, r=r, rng=rng)["err"])
            rates.append(errors / blocks)
            print(f"r={r} alpha={alpha:.1f}  BLER={errors}/{blocks}={errors / blocks:.3g}")
        curves[r] = rates

    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    markers = {50: "s", 100: "o"}
    for r, rates in curves.items():
        ax.plot(list(alphas), rates, marker=markers.get(r, "o"), label=f"{r} reads")
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel("Error scale alpha")
    ax.set_ylabel("Block error rate")
    ax.set_title(f"Starter code, {code['n_symbols']} symbols, {blocks} blocks per point")
    ax.legend()
    ax.grid(True)
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {out}")


def _run_until(code, alpha, r, rng, target_errors, max_blocks, word_len=None):
    """Blocks at one alpha until target_errors block errors or max_blocks blocks."""
    block_errors = bit_errors = rounds = converged = blocks = 0
    while block_errors < target_errors and blocks < max_blocks:
        res = starter_block(code, alpha=alpha, r=r, word_len=word_len, rng=rng)
        block_errors += int(res["err"])
        bit_errors += int(res["bit_errors"])
        rounds += int(res["rounds"])
        converged += int(res["converged"])
        blocks += 1
    return {
        "blocks": blocks,
        "block_errors": block_errors,
        "bit_errors": bit_errors,
        "rounds": rounds,
        "converged": converged,
    }


def _load_longer(path, alphas):
    """Cached counts for one check count. Missing points are NaN."""
    empty = {key: np.full(len(alphas), np.nan) for key in
             ("blocks", "block_errors", "bit_errors", "rounds", "converged")}
    if not path.is_file():
        return empty
    data = np.load(path)
    if data["alphas"].shape != np.shape(alphas) or not np.allclose(data["alphas"], alphas):
        return empty
    return {key: np.asarray(data[key], dtype=float) for key in empty}


def _save_longer(path, alphas, counts):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, alphas=np.asarray(alphas, dtype=float), **counts)


def _break_gaps(alphas, values, gap=0.15):
    """Drop unfinished alphas. A gap in alpha breaks the line instead of bridging it."""
    xs, ys = [], []
    previous = None
    for alpha, value in zip(alphas, values):
        if not np.isfinite(value):
            continue
        if previous is not None and alpha - previous > gap:
            xs.append(np.nan)
            ys.append(np.nan)
        xs.append(alpha)
        ys.append(value)
        previous = alpha
    return xs, ys


def plot_longer(
    n_bits=2048,
    check_counts=(1280, 1536),
    row_weights=None,
    word_len=None,
    r=100,
    target_errors=10,
    max_blocks=40,
    stop_bler=0.5,
    path="results/longer_bler.png",
):
    """Block error, bit error, and decoder rounds for a binary code on composite symbols.

    n_bits is 8 times the number of symbols. word_len is the inner word, in
    symbols. The default is one word covering the whole block, which is the
    256-symbol run. Alpha steps by 0.1 from 0 to 1.6. Each point stops after
    target_errors block errors or max_blocks blocks. Once a point is above
    stop_bler, higher alphas are left unrun. Finished points are cached under
    results/, so an interrupted run resumes.

    Run:  python ldpc_binary.py longer
    """
    import time
    from pathlib import Path
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    alphas = tuple(round(0.1 * i, 1) for i in range(17))
    colors = ("#0072B2", "#E69F00")
    markers = ("s", "o")
    curves = []

    n_symbols = n_bits // 8
    if word_len is None:
        word_len = n_symbols
    if row_weights is None:
        row_weights = (12,) * len(check_counts)
    print(
        f"{n_symbols} symbols, {n_bits} bits, {n_symbols // word_len} words "
        f"of {word_len}, {r} reads, alpha 0 to 1.6 in steps of 0.1"
    )
    print(
        f"each point stops after {target_errors} block errors or {max_blocks} blocks; "
        f"higher alphas stop once the block error rate exceeds {stop_bler:g}"
    )

    for checks, row_weight, color, marker in zip(check_counts, row_weights, colors, markers):
        code = make_starter_code(n_bits=n_bits, n_checks=checks, row_weight=row_weight)
        rate = code["K"] / code["n_bits"]
        label = f"{checks} checks, rate {rate:.2f}"
        print(
            f"code: {code['n_bits']} bits, {code['n_checks']} checks, "
            f"K={code['K']}, rate={rate:.3f}, {code['n_symbols']} symbols"
        )
        cache = Path("results") / (
            f"longer_n{n_bits}_w{word_len}_c{checks}_r{r}_e{target_errors}_b{max_blocks}.npz"
        )
        counts = _load_longer(cache, alphas)
        rng = np.random.default_rng(checks)

        for k, alpha in enumerate(alphas):
            if np.isfinite(counts["blocks"][k]):
                done = counts["block_errors"][k] / counts["blocks"][k]
                print(
                    f"  checks={checks} alpha={alpha:.1f}  "
                    f"cached BLER={int(counts['block_errors'][k])}/{int(counts['blocks'][k])}={done:.3g}"
                )
                if done > stop_bler:
                    break
                continue
            t0 = time.perf_counter()
            point = _run_until(code, alpha, r, rng, target_errors, max_blocks, word_len)
            for key in counts:
                counts[key][k] = point[key]
            _save_longer(cache, alphas, counts)
            bler = point["block_errors"] / point["blocks"]
            ber = point["bit_errors"] / (point["blocks"] * code["n_bits"])
            print(
                f"  checks={checks} alpha={alpha:.1f}  "
                f"BLER={point['block_errors']}/{point['blocks']}={bler:.3g}  "
                f"BER={ber:.3g}  mean rounds={point['rounds'] / point['blocks']:.2f}  "
                f"converged={point['converged']}/{point['blocks']}  "
                f"({time.perf_counter() - t0:.0f} s)"
            )
            if bler > stop_bler:
                break

        curves.append({
            "label": label,
            "color": color,
            "marker": marker,
            "alphas": alphas,
            "bler": counts["block_errors"] / counts["blocks"],
            "ber": counts["bit_errors"] / (counts["blocks"] * code["n_bits"]),
            "rounds": counts["rounds"] / counts["blocks"],
        })

    fig, axes = plt.subplots(3, 1, figsize=(6.8, 9.0), sharex=True)
    panels = (
        ("bler", "Block error rate", (-0.05, 1.05)),
        ("ber", "Bit error rate", None),
        ("rounds", "Mean decoder rounds", (0.0, 8.5)),
    )
    for ax, (key, ylabel, ylim) in zip(axes, panels):
        for curve in curves:
            xs, ys = _break_gaps(curve["alphas"], curve[key])
            ax.plot(xs, ys, color=curve["color"], marker=curve["marker"], label=curve["label"])
        ax.set_ylabel(ylabel)
        ax.grid(True)
        if ylim is not None:
            ax.set_ylim(*ylim)
        ax.legend(loc="best")
    axes[-1].set_xlabel("Error scale alpha")
    axes[0].set_title(f"{n_symbols} symbols, {n_symbols // word_len} words of {word_len}, {r} reads")
    fig.tight_layout()
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"saved {out}")


def plot_figure():
    """2048 symbols, the paper block length, as 16 inner words of 128.

    One binary code covers the whole block. The two check counts keep the
    rates of the 256-symbol run, about 0.38 and 0.25. Row weight 14 keeps
    every bit on a check without making belief propagation fail.

    Run:  python plots.py bler --mode figure
    """
    plot_longer(
        n_bits=2048 * 8,
        check_counts=(10240, 12288),
        row_weights=(14, 14),
        word_len=128,
        path="results/figure_bler.png",
    )


if __name__ == "__main__":
    import sys
    import numpy as np

    if len(sys.argv) > 1 and sys.argv[1] == "plot":
        plot_starter()
    elif len(sys.argv) > 1 and sys.argv[1] == "longer":
        plot_longer()
    elif len(sys.argv) > 1 and sys.argv[1] == "figure":
        plot_figure()
    else:
        code = make_starter_code()
        print(
            f"code: {code['n_bits']} bits, {code['n_checks']} checks, "
            f"K={code['K']}, {code['n_symbols']} symbols"
        )
        rng = np.random.default_rng(0)
        result = starter_block(code, alpha=0.2, r=100, rng=rng)
        print(
            f"one block: err={result['err']} converged={result['converged']} "
            f"bit_errors={result['bit_errors']} rounds={result['rounds']}"
        )
