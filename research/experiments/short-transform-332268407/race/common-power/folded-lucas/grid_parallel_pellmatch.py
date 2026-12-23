"""Assign the outer gap primes and independently check the extended Proth panel."""

from hashlib import sha256
from math import comb, factorial, isqrt

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pellgap import (
    LABEL_PRIME,
    Q_BITS,
    SURVIVORS,
    M,
    R,
    T,
    primary_mask,
    special_congruences,
)
from grid_strip_holdout import small_primes
from sieve import prime_stats

HALF = 3 * T // 2
END = HALF + (1 << 21)
LIVE = 7_151_360
MASK_SHA = "6d93e97125606c008000a7d7a376f3e80b2bcda30f01b21d5e6dec98dc65f96d"


def primes(low, high):
    """Prime values in (low, high] for the three intervals above T."""
    assert low >= T and high <= 2 * T
    size = 1 << 20
    trial = tuple(small_primes(isqrt(high)))
    for base in range(low + 1, high + 1, size):
        length = min(size, high + 1 - base)
        flags = np.ones(length, np.bool_)
        for p in trial:
            flags[-base % p :: p] = False
        yield base + np.flatnonzero(flags).astype(np.int32)


def assignments():
    """Pair each missing gap displacement with a distinct available prime."""
    values = np.concatenate(list(primes(T, 2 * T)))
    low = prime_stats(T)
    high = prime_stats(2 * T)
    assert (values.size, int(values.sum())) == (high[0] - low[0], high[1] - low[1])
    missing = values[values % 3 == 1]
    available = values[values <= HALF]
    assert (len(missing), len(available)) == (1_822_913, 1_839_597)
    for c in range(1, 5):
        p = missing[missing % 5 == c]
        q = available[available % 5 == 2 * c % 5]
        assert len(p) <= len(q)
        # K = -(R+p)Q mod q for assigned q. For the rest, K = -(3T+2)Q.
        yield p, q[: len(p)], q[len(p) :]


def check_gap(mask):
    """Independently replay the extra strikes by the corresponding label progressions."""
    active = np.unpackbits(np.frombuffer(mask, np.uint8), bitorder="little")
    covered = 0
    for p, q, unused in assignments():
        bad = (R + p - 2) // 3
        assert np.all(2 + 3 * bad == R + p)
        assert np.all((T <= bad) & (bad < 2 * T))
        inside = bad % q
        assert np.all(inside == bad - q) and np.all(inside < T)
        assert np.all((R - 2 - 3 * inside) % 5 == 0)
        assert not np.any(active[inside])
        assert np.all(unused > T)
        print(
            "Residue mod 5, needed, available, unused",
            p[0] % 5,
            len(p),
            len(q) + len(unused),
            len(unused),
        )
        covered += len(q)
    assert covered == 1_822_913
    # Include the isolated +2T case in the target and every power in the enlarged gap.
    special = list(special_congruences(R, 2 * T))
    assert len(special) == 28 and special[-1] == (2 * T, 402_653_729)
    assert all(6 * T < p < 1 << 29 and fmpz(p).is_prime() for d, p in special)
    assert len({p for _, p in special}) == len(special)
    assert all((R - d) % 3 == 2 and abs(d) & (abs(d) - 1) == 0 for d, _ in special)


def size_bound():
    """Bound the bit length of the full CRT period by counting bit lengths of primes."""
    assert M % 31 == 0 and M % 2 and END.bit_length() == 27
    assert LABEL_PRIME > (1 << 29) and fmpz(LABEL_PRIME).is_prime()
    # The formula includes one bit for 2 and two bits for 3, both outside the product.
    bits = 27 * prime_stats(END)[0] - sum(prime_stats(1 << j)[0] for j in range(1, 27))
    bits += 28 * 29 + 35
    free = M - Q_BITS - bits
    assert bits == 151_317_290 and free == 875_517 and 2 * Q_BITS > M + 28
    print("CRT period below power of two, free bits", bits, free)
    return free


def last_band(mask):
    """K is 1 modulo each trial prime in this last interval."""
    hits = []
    count = total = 0
    for values in primes(HALF, END):
        count += len(values)
        total += int(values.sum())
        for q in values.tolist():
            r = -pow(2, -M, q) % q
            t = ((r - 2) * pow(3, -1, q)) % q
            if t < T and mask[t // 8] & (1 << (t % 8)):
                assert fmpz(q).is_prime() and (1 + (2 + 3 * t) * pow(2, M, q)) % q == 0
                hits.append((t, q))
    low = prime_stats(HALF)
    high = prime_stats(END)
    assert (count, total) == (high[0] - low[0], high[1] - low[1])
    assert len({t for t, _ in hits}) == SURVIVORS - LIVE
    print("Final band primes, incidences, distinct exclusions", count, len(hits), SURVIVORS - LIVE)
    print("First and last", hits[0], hits[-1])
    return hits


def masks(check=False):
    earlier = primary_mask()
    if check:
        check_gap(earlier)
    selected = earlier.copy()
    for t, _ in last_band(earlier):
        selected[t // 8] &= ~(1 << (t % 8))
    assert int.from_bytes(selected, "little").bit_count() == LIVE
    assert sha256(selected).hexdigest() == MASK_SHA
    eliminated = (int.from_bytes(earlier, "little") ^ int.from_bytes(selected, "little")).to_bytes(
        T // 8, "little"
    )
    return selected, eliminated


def model():
    """Probability of one through three primes under the stated marginal and joint bounds."""
    low, high = arb(125) / 10**9, arb(165) / 10**9
    reference = arb.const_euler().exp() * arb(END).log() / (arb(2).log() * M)
    assert low < reference < high
    x = LIVE * high
    assert (x / (1 - high)) ** 3 < 6
    independent = sum(comb(LIVE, k) * low**k * (1 - low) ** (LIVE - k) for k in range(1, 4))
    error = 221 * x**13 / factorial(13)
    for k in range(3, 12, 2):
        error += (1 + comb(k - 1, 3)) * x**k * comb(k, 2) / (factorial(k) * (END - k - 1))
    exact = independent - error
    repeated = arb(4) * LIVE / (26 * END)
    assert exact - repeated > arb("0.55")
    print(
        "Reference, independent, allowance, exact floor, raw floor",
        *(float(z) for z in (reference, independent, error, exact, exact - repeated)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to replay the checks")
    ctx.threads = 1
    ctx.prec = 160
    size_bound()
    masks(check=True)
    model()
