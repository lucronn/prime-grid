"""Select one rotation of the odd stripe across all fields, with d14 exchanges."""
from collections import Counter
from random import Random

from flint import nmod_poly
import numpy as np

from gfn_discovery_parity_check import output_limit
from gfn_family_gauge import (
    K, LIMIT, PRIMES, R, errors, next_peak, pair_sum, scaled, short_square, terminal_pad,
)


SHIFTS = sorted(set(range(-16, 17)) | set(range(-32768, 32768, 8192)), key=lambda a: (abs(a), a))


def reversed_index(d):
    result = np.zeros(1, dtype=np.int64)
    for j in range(d):
        result = np.concatenate([2 * result, 2 * result + 1])
    return result


REV = reversed_index(16)


def permutation(a):
    # The root exponent is 1+2*rev(g) modulo 2^17, up to sign.
    odd = ((2 * REV + 1) * (2 * a - 1)) % (1 << 17)
    return REV[odd // 2]


def incoming16(q, err):
    # Fold U at the terminal with |x| <= q+K. The extreme bins cover
    # at most |q-K| beyond [0,q] on each side, also for q below K.
    assert terminal_pad(q) <= q + K
    low = q + 2 * abs(q - K)
    high = q + pair_sum(scaled(terminal_pad(q), err[1 << 17:]))
    cap = np.maximum(high, low)
    assert cap.max() <= q + K and cap.max() < LIMIT
    return cap


def incoming14(q, err, cap, indices, mirror=False):
    vv = q + pair_sum(scaled(cap, err[1 << 16:1 << 17][indices]))
    uu = q + 2 * abs(q - K)
    bound = np.maximum(vv, uu)
    assert bound.max() < LIMIT
    row = err[1 << 15:1 << 16]
    even = np.arange(len(row)) % 2 == 0
    natural = next_peak(q, bound, np.where(even, row[::-1], row))
    exchanged = next_peak(q, bound, np.where(even, row, row[::-1]))
    swap = natural >= LIMIT
    if mirror:
        swap |= swap[::-1].copy()
    return np.where(swap, exchanged, natural), swap


def finish_bounds(q, err, cap, *, local=False):
    assert cap.max() < LIMIT
    peak = 0
    for d in range(14, -1, -1):
        n = 1 << d
        peak = max(peak, int(cap.max()))
        row = err[n:2*n]
        residual = np.where(np.arange(n) % 2 == 0, row[::-1], row)
        if local and d == 13:
            # A corrected weighted arm may use either t or its reciprocal.
            # D on a plain arm stays within the incoming cap.
            residual = np.maximum(row, row[::-1])
            assert np.all((q * LIMIT + cap * (q // 2)) // R <= cap)
        if d == 0:
            result = int((q * LIMIT + cap[0] * residual[0]) // R)
            for j in range(-2, 3):
                start = max(-int(cap[0]), j * K - K // 2)
                end = min(int(cap[0]), j * K + K // 2 - 1)
                if start <= end:
                    result = max(result, abs(start - j * q), abs(end - j * q))
            assert result <= output_limit(q), (q, result, output_limit(q))
            return peak, result
        if d % 2:
            cap = next_peak(q, cap, residual)
        else:
            pad = max(q - K, 2 * (K - q))
            gain = scaled(cap, residual)
            cap = q + pad + np.maximum(gain[::2], gain[1::2])
        assert cap.max() < LIMIT, (q, d, cap.max())


def search():
    assert np.array_equal(permutation(0), np.arange(65535, -1, -1))
    order = {a: permutation(a) for a in SHIFTS}
    misses, changes, peaks = Counter(), Counter(), Counter()
    for q in PRIMES:
        err = errors(q)
        cap = incoming16(q, err)
        # Bound every rotation together if the largest possible residual suffices.
        worst = q + 2 * ((int(cap.max()) * (q // 2) + R - 1) // R)
        worst = max(worst, q + 2 * abs(q - K))
        if worst + (q * LIMIT + worst * (q // 2)) // R < LIMIT:
            continue
        for a, indices in order.items():
            incoming, swap = incoming14(q, err, cap, indices)
            misses[a] += int((incoming >= LIMIT).sum())
            changes[a] += int(swap.sum())
            peaks[a] = max(peaks[a], int(incoming.max()))
    scores = sorted((misses[a], abs(a), changes[a], a) for a in SHIFTS)
    print("Shift, failures, changed subtrees, peak in examined fields")
    for a in SHIFTS:
        print(a, misses[a], changes[a], peaks[a])
    return scores[0][3]


def confirm(a):
    peak, last, carry, changes = 0, 0, 0, 0
    indices = permutation(a)
    mirrored, failures, mirror_peak = 0, 0, 0
    for q in PRIMES:
        err = errors(q)
        cap = incoming16(q, err)
        incoming, swapped = incoming14(q, err, cap, indices)
        symmetric, switches = incoming14(q, err, cap, indices, mirror=True)
        mirrored += int(switches.sum())
        failures += int((symmetric >= LIMIT).sum())
        mirror_peak = max(mirror_peak, int(symmetric.max()))
        if symmetric.max() < LIMIT:
            finish_bounds(q, err, symmetric)
        if swapped.any():
            print("q and changed d14 indices", q, np.flatnonzero(swapped).tolist())
        changes += int(swapped.sum())
        peak = max(peak, int(incoming.max()))
        rest, out = finish_bounds(q, err, incoming)
        last, carry = max(last, rest), max(carry, out)
    print("Shift, exchanges, peak at d14, peak through d0, carry", a, changes, peak, last, carry)

    print("With symmetric orders, changes, failures, d14 peak", mirrored, failures, mirror_peak)


def destination(i, a):
    # Undo the last rotation first. A multiple of 32 does not change bit 3.
    return i - 32 * a * ((i >> 4) & 1) - 16 * ((i >> 3) & 1)


def recover(raw, q, a, signed=True):
    out = [None] * len(raw)
    for i, x in enumerate(raw):
        turn, slot = divmod(destination(i, a), len(raw))
        assert out[slot] is None
        out[slot] = (-x if signed and turn % 2 else x) % q
    return out


def validate(a):
    rng = Random(202612231954)
    checks = words = 0
    errors_seen = Counter()
    for q in PRIMES:
        for n in (128, 256, 512):
            nodes = range(n // 128)
            for swaps in (set(), set(nodes), {g for g in nodes if g % 2}):
                data = [rng.randrange(-q, q) for _ in range(n)]
                poly = nmod_poly(data, q)
                full = poly * poly
                scale = n // 8 * pow(R, -1, q)
                expected = [int((full[i] - full[i+n]) * scale) for i in range(n)]
                raw = short_square(data, q, a, swaps)
                assert recover(raw, q, a) == expected
                errors_seen["stale shift"] += recover(raw, q, 0) != expected
                errors_seen["no sign"] += recover(raw, q, a, False) != expected
                bad = raw.copy()
                bad[0] += 1
                errors_seen["coefficient"] += recover(bad, q, a) != expected
                words += n
                checks += 1
    assert all(n == checks for n in errors_seen.values())
    print("Corrected short tests, coefficients, faults", checks, words, errors_seen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    best = search()
    confirm(best)
    validate(best)

