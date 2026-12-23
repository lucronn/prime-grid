"""A centered quadratic Proth row with one short block of coefficient addresses."""

from fractions import Fraction
from math import gcd
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldisk import T, prime_segments
from grid_parallel_pelldiskmid import digest, forward, square_rate
from grid_parallel_pelldiskmidnine import (
    SIZE,
    fourth_root,
    masked_floor,
    sparse_pairs,
    sparse_x,
    strike,
)
from sieve import prime_stats

Q = 166_096_408


def label(t, j):
    d = 27 + 50 * j
    multiple, remainder = divmod(t * t + d * d - 10, 25)
    assert not remainder and multiple % 2 == 1
    return 1 + multiple * t * t


def start_d(t):
    """Odd d giving Gaussian coordinates integral modulo 25 at a smaller exponent."""
    return next(d for d in range(1, 50, 2) if (3 * (t * t - 5) - 4 * t * d) % 25 == 0)


def offset(j, first=27):
    return j * (first + 25 * j) // 2


def screen(q, size, bound, first=27):
    """Solve the two possible signed congruences in d for each odd prime."""
    small = pow(2, q // 2, 125)
    fifth = [
        j
        for j in range(5)
        if ((small**2 - 5) ** 2 + small**2 * (first + 50 * j) ** 2) % 125 == 0
    ]
    assert len(fifth) == 1
    keep = bytearray([1]) * size
    keep[fifth[0] :: 5] = bytes((size + 4 - fifth[0]) // 5)
    inv = np.array(
        [(-pow(p, -1, 50)) % 50 if gcd(p, 50) == 1 else 0 for p in range(50)],
        dtype=np.int64,
    )
    count, total = 2, 7
    singular = []
    for p in prime_segments(2, bound):
        p = p[p != 5]
        count += len(p)
        total += int(p.sum())
        t = forward(p, q // 2)
        residue = (t * t - 5) % p
        active = (p % 4 == 1) | (residue == 0)
        p, t, residue = p[active], t[active], residue[active]
        if not len(p):
            continue
        unit = residue != 0
        roots = np.zeros_like(p)
        roots[unit] = fourth_root(p[unit])
        inverse = np.ones_like(p)
        for bit in bin(q // 2)[2:]:
            inverse = inverse * inverse % p
            if bit == "1":
                inverse = (inverse + p * (inverse & 1)) >> 1
        assert np.all(t * inverse % p == 1)
        root = (residue * inverse % p) * roots % p
        step = (1 + p * inv[p % 50]) // 50
        for sign in (-1, 1):
            j = ((sign * root - first) % p) * step % p
            d = (first + 50 * j) % p
            assert np.all((residue**2 + (d * t % p) ** 2) % p == 0)
            if sign == 1:
                strike(keep, j[unit], p[unit])
            else:
                singular.extend(zip(p[~unit].tolist(), j[~unit].tolist(), strict=True))
                strike(keep, j, p)
    assert (count, total) == prime_stats(bound)
    return np.frombuffer(keep, dtype=np.uint8), fifth[0], singular


def tails(q, first, count):
    """Read the whole short interval from one lift of the signed rectangle."""
    period = 1 << q
    stride = period // 8
    start = (stride + (first * first - 185) // 8) // 25
    length = 1 + offset(count - 1, first)
    assert start + length <= stride // 4
    bits = np.zeros(length, dtype=np.uint8)
    visits = 0
    radius = period // 128
    for lo in range(-radius, radius, 1 << 15):
        u = np.arange(lo, min(lo + (1 << 15), radius), dtype=np.int64)
        visits += len(u)
        x = 32 * u + 11
        # Solve y^2=(1+7Q−x^2)/8 mod Q, with the sign y=1 mod 4.
        residue = ((1 + 7 * period - x * x) // 8) % period
        y, negative = sparse_x(1 - residue, q)
        y = np.where(y % 4 == 1, y, negative)
        y = np.where(y >= period // 4, y - period // 2, y)
        assert np.all(y % 4 == 1)
        clipped = np.abs(y) < period // 8
        norms = x[clipped] ** 2 + 8 * y[clipped] ** 2
        assert np.all(norms % (8 * period) == 1 + 7 * period)
        positions = norms // (8 * period) - start
        selected = positions[(positions >= 0) & (positions < length)]
        np.bitwise_xor.at(bits, selected, 1)
    assert visits == period // 64
    return bits


def hasse_check(q, first, expected, shift=0):
    """Independently expand near X=1 at a reduced size, retaining the top band."""
    period = 1 << q
    stride = period // 8
    size = stride // 4
    beta = 7 * stride // 8 - 2
    start = (stride + (first**2 - 185) // 8) // 25 + shift
    u = np.arange(-period // 128, period // 128, dtype=np.int64)
    v = np.arange(-period // 32, period // 32, dtype=np.int64)
    g = 16 * u * u + 11 * u
    h = 2 * v * v + v
    positions = np.full(stride, -1, dtype=np.int64)
    positions[h % stride] = h
    partner = positions[(beta - g) % stride]
    indices = (g[partner >= 0] + partner[partner >= 0] - beta) // stride
    assert np.all((indices >= 0) & (indices < size))
    width = 1 << (len(expected) - 1).bit_length()
    assert start + width <= size
    forward = (start - 1 - indices) % size
    reverse = (indices - start - width) % size
    assert np.array_equal(recover_band(forward, size, width)[: len(expected)], expected)
    if shift:
        for i in (4130, 17924):
            if i < len(expected):
                # Lucas' criterion on the unreduced list of signed pairs.
                degree = size - 1 - i
                parity = np.count_nonzero((forward & degree) == degree) % 2
                assert parity == sum(int(expected[s]) for s in submasks(i)) % 2
    assert np.array_equal(
        recover_band(reverse, size, width)[::-1][: len(expected)], expected
    )


def recover_band(exponents, size, width):
    """Expand (1+Z)^e and invert the subset sums on the highest coefficients."""
    coeff = np.bincount(exponents, minlength=size).astype(np.uint8) & 1
    step = 1
    while step < size:
        rows = coeff.reshape(-1, 2 * step)
        rows[:, :step] ^= rows[:, step:]
        step *= 2
    top = coeff[::-1][:width].copy()
    direct = [sum(int(top[j]) for j in submasks(i)) % 2 for i in range(min(width, 64))]
    step = 1
    while step < width:
        rows = top.reshape(-1, 2 * step)
        rows[:, step:] ^= rows[:, :step]
        step *= 2
    assert np.array_equal(top[: len(direct)], direct)
    return top


def reduced():
    labels = primes = raw_hits = slots = 0
    for q in range(14, 27, 2):
        t = 1 << (q // 2)
        first = start_d(t)
        values = []
        for d in range(first, t // 2, 50):
            a, ar = divmod(3 * (t * t - 5) - 4 * t * d, 25)
            b, br = divmod(4 * (t * t - 5) + 3 * t * d, 25)
            assert ar == br == 0 and b % 8 == 4
            n = a * a + b * b
            assert 25 * n == (t * t - 5) ** 2 + t * t * d * d
            assert n % (8 * t * t) == 1 + 7 * t * t and n < t**4 // 16
            values.append(n)
        flags, _, _ = screen(q, len(values), 1000, first)
        wheel = int(fmpz.primorial_ui(1000))
        assert flags.tolist() == [int(gcd(n, wheel) == 1) for n in values]
        raw, primitive = sparse_pairs(q, values)
        direct = [int(fmpz(n).is_prime()) for n in values]
        assert primitive.tolist() == direct
        assert all(
            (pow(2, 25 * (n - 1) // 4, n) == n - 1) == flag
            for n, flag in zip(values, direct, strict=True)
        )
        start = process_time()
        window = tails(q, first, len(values))
        elapsed = process_time() - start
        targets = [offset(j, first) for j in range(len(values))]
        assert np.array_equal(window[targets], raw)
        hasse_check(q, first, window)
        if len(window) > 639:
            hasse_check(q, first, window[639:], shift=639)
        slots += len(window)
        labels += len(values)
        raw_hits += int(raw.sum())
        primes += sum(direct)
        print(
            "q, initial d, positions, labels, raw, primes, lift ms",
            q,
            first,
            len(window),
            len(values),
            int(raw.sum()),
            sum(direct),
            round(1000 * elapsed, 3),
        )
    print("Full window checks, labels, raw, prime", slots, labels, raw_hits, primes)


def proof_controls():
    wheel = int(fmpz.primorial_ui(1000))
    total = actual = 0
    for q in range(48, 369, 40):
        t = 1 << (q // 2)
        flags, _, _ = screen(q, 1024, 1000)
        for j, flag in enumerate(flags):
            n = label(t, j)
            assert bool(flag) == (gcd(wheel, n) == 1)
            prime = bool(fmpz(n).is_prime())
            assert (pow(2, 25 * (n - 1) // 4, n) == n - 1) == prime
            actual += int(prime)
            total += 1
    print("Same d progression, proof labels and primes", total, actual)


def square_bound():
    """Remove inert primes in the first doubling interval from the prior bound."""
    rate = square_rate()
    inert = 0
    for p in prime_segments(T, 2 * T):
        skipped = p[p % 4 == 3]
        if len(skipped):
            inert += len(skipped)
            last = int(skipped[-1])
            rate -= Fraction(len(skipped), last * (last - 1))
    print("Inert primes removed from square allowance, rate", inert, float(2 * rate))
    return 2 * rate


def address_cost(flags):
    """Count the submask reads for the two index orders without constructing them."""
    histogram = np.zeros(59, dtype=np.int64)
    small = []
    for start in range(0, SIZE, 1 << 20):
        j = np.flatnonzero(flags[start : start + (1 << 20)]) + start
        address = offset(j)
        weight = np.bitwise_count(address)
        histogram += np.bincount(weight, minlength=len(histogram))
        small.extend(j[weight == 5].tolist())
    one = sum(int(num) << i for i, num in enumerate(histogram))
    two = sum(int(num) << min(i, 58 - i) for i, num in enumerate(histogram))
    assert (one, two) == (133015249643171968, 2189760148140160)
    assert int(histogram[:5].sum()) == 0 and len(small) == 2
    print("Five-bit indices, one and two orientations", small, one, two)


def submasks(mask):
    current = mask
    while True:
        yield current
        if current == 0:
            return
        current = (current - 1) & mask


def neighbor_mod(i, modulus):
    """Compute M_i modulo any modulus, including powers of five."""
    x = pow(2, Q, 25 * modulus)
    quotient, remainder = divmod(x * (x + 719 + 200 * i), 25)
    assert not remainder
    return (1 + quotient) % modulus


def check_shift(flags):
    """Check every nuisance term in two top coefficients at the same origin."""
    # Each entry gives primes of valuation one and an optional nonsquare witness.
    witnesses = {
        639: ((6271,), 0),
        641: ((17,), 7),
        643: ((3, 19), 5),
        671: ((23,), 0),
        673: ((735239,), 0),
        1151: ((7,), 0),
        1155: ((5,), 0),
        1663: ((94327,), 0),
        1667: ((13,), 0),
        2175: ((5,), 0),
        2179: ((12601,), 5),
        4735: ((13,), 0),
        4737: ((37,), 0),
        4767: ((41,), 3),
        17023: ((433,), 5),
        17027: ((7,), 0),
        17535: ((33469,), 0),
        17539: ((17,), 7),
        18047: ((13,), 0),
        18051: ((41,), 3),
        18559: ((17,), 11),
    }
    needed = set()
    for j, k in ((19, 4130), (38, 17924)):
        assert flags[j] and offset(j) == 639 + k
        needed.update(639 + s for s in submasks(k) if s != k)
    assert needed == witnesses.keys()
    for i, (primes, r) in witnesses.items():
        assert len(primes) == 1 or primes == (3, 19)
        multiple = 1
        for p in primes:
            assert fmpz(p).is_prime()
            residue = neighbor_mod(i, p * p)
            assert residue and residue % p == 0
            multiple *= p
        if r:
            assert fmpz(r).is_prime() and multiple % 8 == 1
            assert pow(multiple * neighbor_mod(i, r), (r - 1) // 2, r) == r - 1
        else:
            assert multiple % 8 in (5, 7)
    print("Origin 639, certified zeros, isolated labels", len(needed), [19, 38])


def prize():
    assert Q % 40 == 8 and start_d(pow(2, Q // 2, 25)) == 27
    assert (27 + 50 * (SIZE - 1)) ** 2 < 1 << 66
    base = (2 * Q * arb(2).log() - arb(25).log()) / arb(10).log()
    upper = base + (1 + arb(2) ** (-64)).log() / arb(10).log()
    assert 100000000 < base < upper < 100000001
    print("log10 interval", base, upper)
    start = process_time()
    flags, fifth, singular = screen(Q, SIZE, T)
    seconds = process_time() - start
    count = int(flags.sum())
    assert fifth == 0 and singular == [(251, 135)]
    assert count == 15190681 and flags.argmax() == 19
    assert (
        digest(flags)
        == "93b91051491f38e3438260dce0f356056a0c51db8e520a5553e8fc29aee35783"
    )
    print(
        "Survivors, first j, seconds, digest",
        count,
        int(flags.argmax()),
        seconds,
        digest(flags),
    )
    print(
        "Window length, first offset, first popcount",
        offset(SIZE - 1) + 1,
        offset(19),
        offset(19).bit_count(),
    )
    address_cost(flags)
    check_shift(flags)
    mean = Fraction(110 * count, 10**9)
    delta = count * square_bound()
    print("Mean and composite charge", float(mean), float(delta))
    print("Conditional 25-answer floor", float(masked_floor(mean, delta)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    reduced()
    proof_controls()
    prize()
