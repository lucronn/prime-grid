"""Classical Fourier decoding of one-bit responses on related squares."""
import json
from math import gcd, isqrt
from pathlib import Path
import sys
from time import perf_counter, process_time

import numpy as np


def small_prime(n):
    return n > 1 and all(n % q for q in range(2, isqrt(n)+1))


def label_sequences(n, slope, intercepts, length):
    """Generate all labels from three starting squares per row."""
    step = slope*slope % n
    start = intercepts*intercepts % n
    first = ((slope + intercepts)**2 - start) % n
    j = np.arange(length, dtype=np.int64)
    return (start[..., None] + first[..., None]*j + step[..., None]*(j*(j-1))) % n


def generation_checks():
    count = 0
    for n in (31, 55, 127, 175):
        strides = np.arange(n)[:, None]
        starts = np.arange(n)[None, :]
        labels = label_sequences(n, strides, starts, 12)
        expected = (starts[..., None] + strides[..., None]*np.arange(12))**2 % n
        np.testing.assert_array_equal(labels, expected)
        value = starts**2 % n
        diff = ((starts+strides)**2-value) % n
        for j in range(12):
            assert np.all(labels[..., j] == value)
            value = (value+diff) % n
            diff = (diff+2*strides**2) % n
        count += labels.size
    return count


def peak(signals, u, threshold):
    """Threefold oversampling. Dither is a fraction of one frequency cell."""
    length = signals.shape[-1]
    freq = 3*length
    phases = np.exp((-2j*np.pi/freq) * u[:, None, None]*np.arange(length))
    amp = np.fft.fft(signals*phases, n=freq, axis=-1)/length
    power = np.abs(amp)**2
    scores = np.minimum(1, power / threshold).prod(axis=1)
    tied = scores == scores.max(axis=1, keepdims=True)
    return np.where(tied, power.sum(axis=1), -1).argmax(axis=1)


def replay_grid(p, length):
    """Full finite-field average of both variance identities on a small grid."""
    freq = 3*length
    x = np.arange(p)
    g = (x*x % p)/(p-1)*2-1
    weights = (abs(np.fft.fft(g))/p)**2
    residual = weights.copy()
    residual[[1, -1]] = 0
    variance = real_error = 0
    j = np.arange(length)
    for slope in range(p):
        y = (x[:, None]+slope*j) % p
        observed = g[y]
        for shift in x:
            u = shift/p
            grid = (np.arange(freq)+u)/freq
            fourier = np.exp(-2j*np.pi*j[:, None]*grid)
            transform = observed @ fourier / length
            for_spectrum = (np.exp(2j*np.pi*slope*x[:, None]*j/p) @ fourier)/length
            expected = weights @ (abs(for_spectrum)**2)
            np.testing.assert_allclose((abs(transform)**2).mean(axis=0), expected, atol=1e-12)
            tail = residual @ (abs(for_spectrum)**2)
            variance += np.sum((tail-residual.sum()/length)**2)
            chosen = round(freq*slope/p-u) % freq
            main = np.fft.fft(g)[1]/p * np.exp(2j*np.pi*x/p)*for_spectrum[1, chosen]
            real_error += np.mean(abs(transform[:, chosen]-main)**2)
    exact_variance = freq * 2*sum(s*s for s in range(1, length))/length**4 * (residual**2).sum()
    assert abs(variance/p**2 - exact_variance) < 1e-12
    assert abs(real_error/p**2 - (weights.sum()-weights[1])/length) < 1e-12
    return p**2*freq


def probes(n, rng):
    """Build fixed functions of each square. Full roots are used only for controls."""
    prime = small_prime(n)
    t = np.arange((n+1)//2, dtype=np.int64)
    z = t*t % n
    cosine = np.cos(2*np.pi*t/n)
    expected = np.where(cosine > 0, 1, -1)
    if not prime:
        a = next(q for q in range(2, isqrt(n)+1) if n % q == 0)
        b = n//a
        assert small_prime(b) and gcd(a, b) == 1
        h = 2*b*pow(b, -1, a)-1
        assert h % a == 1 and h % b == b-1
        oracle = np.zeros(n)
        target = (cosine + np.cos(2*np.pi*((h*t) % n)/n))/2
        oracle[z] = target
        np.testing.assert_allclose(oracle[z], target, atol=1e-10)
        return {"two_roots": oracle}

    def table(values):
        out = np.zeros(n)
        out[z] = values
        return out

    # The mask is sampled once. Repeating a square always returns the same answer.
    noise = rng.random(len(t))
    bank = {f"fixed_{rate}": table(expected*np.where(noise < rate/100, 1, -1))
            for rate in (60, 65, 70, 75)}
    bank["soft_control"] = table(.52*cosine+.45*rng.choice([-1, 1], size=len(t)))
    fifth = 5*t % n
    bank["fifth"] = table(np.where(4*np.minimum(fifth, n-fifth) < n, 1, -1))
    bank["exact_sign"] = table(expected)
    bank["raw_square"] = table(np.where(4*np.minimum(z, n-z) < n, 1, -1))
    integer_guess = np.sqrt((16*z) % n).astype(np.int64)
    bank["integer"] = table(np.where(((integer_guess+1) % 4) < 2, 1, -1))
    shifted = (z+3) % n
    bank["shifted_character"] = table(np.where(np.isin(shifted, z), 1, -1))
    early = np.fromiter((pow(int(y), (n+1)//8, n) for y in z), dtype=np.int64)
    bank["one_early"] = table(np.where(4*np.minimum(early, n-early) < n, 1, -1))
    return bank


def nearest_checks(n, words, length, ratio):
    """Decode independently with packed NumPy words and randomly ordered exact ties."""
    rng = np.random.default_rng(n+length)
    count = ratio*length
    index = np.arange(1, length+1)
    odd = 2*np.arange(count)+1
    centers = ((odd[:, None]*index+count)//(2*count)) % 2
    packed = np.packbits(centers.astype(np.uint8), axis=1)
    roots = rng.integers(1, n, 256)
    labels = (roots[:, None]**2 % n * index**2) % n
    phase = roots[:, None]*index % n
    ideal = ((4*phase+n)//(2*n)) % 2
    assert np.array_equal(ideal, words["exact_sign"][labels] < 0)
    rate = 65 if length == 320 else 60
    observations = dict(independent=ideal ^ (rng.integers(100, size=ideal.shape) >= rate),
                        fixed=words[f"fixed_{rate}"][labels] < 0,
                        fifth=words["fifth"][labels] < 0,
                        integer=words["integer"][labels] < 0)
    answers = {}
    for name, negative in observations.items():
        received = np.packbits(negative.astype(np.uint8), axis=1)
        winners = []
        for sample, bits in enumerate(received):
            distances = np.bitwise_count(packed ^ bits).sum(axis=1)
            if sample == 0:
                raw = (negative[sample] != centers).sum(axis=1)
                np.testing.assert_array_equal(raw, distances)
            winners.append(rng.choice(np.flatnonzero(distances == distances.min())))
        diff = abs(odd[winners]*n-4*count*np.minimum(roots, n-roots))
        answers[name] = int(np.sum(length*diff <= 2*count*n))
    return answers


def test_tables(n, rng):
    x = np.arange(n, dtype=np.int64)
    truth = np.where(4*np.minimum(x, n-x) < n, 1, -1)
    words = probes(n, rng)
    records = {}
    for name, oracle in words.items():
        g = oracle[x*x % n]
        spectrum = np.abs(np.fft.rfft(g)/n)
        tail = spectrum[0]**4+2*(spectrum[2:]**4).sum()
        records[name] = dict(correct=int(np.sum((g > 0) == (truth > 0))),
                             fundamental_ppm=round(float(spectrum[1])*1e6),
                             other_fourth_1e12=round(float(tail)*1e12),
                             single=[], multiple=0)
        if name == "soft_control":
            assert spectrum[1] > .25 and tail < .25**4/1000
    # Zero intercept, phase-sensitive correlations, no random grid displacement.
    for length in (64, 128, 256, 512, 1024):
        counts = dict.fromkeys(words, 0)
        grid = 8*length
        for _ in range(8):
            slopes = rng.integers(0, n, 32)
            labels = (slopes[:, None]**2 % n * np.arange(1, length+1)**2) % n
            for name, oracle in words.items():
                values = np.pad(oracle[labels], ((0, 0), (1, 0)))
                scores = np.fft.rfft(values, n=grid).real
                winner = scores.argmax(axis=1)
                err = abs(winner*n-grid*np.minimum(slopes, n-slopes))
                counts[name] += int(np.sum(64*err <= grid*n))
        for name, count in counts.items():
            records[name]["single"].append(count)
    # Random offsets and common, shifted grid. Use the settings of the 1/4 row.
    length, copies = 1024, 4
    for _ in range(8):
        slopes = rng.integers(0, n, (8, 1))
        offsets = rng.integers(0, n, (8, copies))
        shift = rng.integers(0, n, 8)
        labels = label_sequences(n, slopes, offsets, length)
        for name, oracle in words.items():
            winner = peak(oracle[labels], shift/n, (.25*.61)**2)
            scaled = winner*n+shift
            grid = 3*length
            folded = np.minimum(scaled, grid*n-scaled)
            err = abs(folded-grid*np.minimum(slopes[:, 0], n-slopes[:, 0]))
            records[name]["multiple"] += int(np.sum(err <= 3*12*n))
    if "exact_sign" in words:
        records["nearest_256_trials"] = {str(size): nearest_checks(n, words, size, ratio)
                                          for size, ratio in ((320, 5), (640, 7))}
    return records


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record on first run only")
    start, cpu = perf_counter(), process_time()
    rng = np.random.default_rng(100235)
    data = dict(recurrence_entries=generation_checks(),
                variance_bins=replay_grid(7, 4)+replay_grid(31, 8),
                lengths=[64, 128, 256, 512, 1024], single_trials=256, multiple_trials=64,
                examples={str(n): test_tables(n, rng) for n in (241663, 364543, 439*449)})
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(data, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == data
    print(data["recurrence_entries"], data["variance_bins"])
    for n, entries in data["examples"].items():
        for name, row in entries.items():
            if name == "nearest_256_trials":
                print(n, name, row)
            else:
                print(n, name, row["fundamental_ppm"], row["single"], row["multiple"])
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
