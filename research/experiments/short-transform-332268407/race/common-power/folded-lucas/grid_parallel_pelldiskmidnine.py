"""Use one odd-square product to flag primes on a quadratic Proth progression."""

from fractions import Fraction
from math import ceil, gcd, isqrt
from random import Random
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldisk import T, prime_segments
from grid_parallel_pelldiskmask import select
from grid_parallel_pelldiskmid import digest, forward, square_rate
from grid_parallel_pelldiskodds import LOW
from sieve import prime_stats

Q = 166_096_406
SIZE = 1 << 27


def label(t, j):
    ell = 1 + 10 * j
    k, rem = divmod(t * t - 4 * ell * t + 5 * ell * ell - 2, 5)
    assert not rem and k % 2
    return 1 + k * t * t


def fourth_root(primes):
    """A square root of -1 for each prime congruent to one modulo four."""
    roots = np.ones_like(primes)
    pending = np.arange(len(primes))
    base = 2
    while len(pending):
        p = primes[pending]
        exponent = (p - 1) // 4
        values = np.ones_like(p)
        for bit in reversed(range(int(exponent.max()).bit_length())):
            values = values * values % p
            multiply = ((exponent >> bit) & 1) != 0
            values[multiply] = base * values[multiply] % p[multiply]
        assert np.all(values)
        found = (values * values % p) == p - 1
        roots[pending[found]] = values[found]
        pending = pending[~found]
        base += 1
    return roots


def strike(keep, indices, primes):
    for index, prime in zip(indices.tolist(), primes.tolist(), strict=True):
        if index < len(keep):
            keep[index::prime] = bytes(1 + (len(keep) - 1 - index) // prime)


def screen(q, size, bound):
    """Solve the two linear conditions of 25N modulo every odd trial prime."""
    assert q % 8 == 6 and 5 <= bound < 1 << 30
    keep = bytearray([1]) * size
    t = pow(2, q // 2, 50)
    fifth = [j for j in range(5) if label(t, j) % 5 == 0]
    assert len(fifth) == 1
    keep[fifth[0] :: 5] = bytes((size + 4 - fifth[0]) // 5)
    inverse = np.array(
        [(-pow(p, -1, 50)) % 50 if gcd(p, 50) == 1 else 0 for p in range(50)],
        dtype=np.int64,
    )
    count, total = 2, 7
    split = repeated = inert_hits = 0
    for p in prime_segments(2, bound):
        p = p[p != 5]
        count += len(p)
        total += int(p.sum())
        t = forward(p, q // 2)
        ramified = t * t % p == 5 % p
        real = p % 4 == 1
        split += int(real.sum())
        repeated += int((real & ramified).sum())
        inert_hits += int((~real & ramified).sum())
        active = real | ramified
        p, t = p[active], t[active]
        if not len(p):
            continue
        roots = np.zeros_like(p)
        distinct = ~ramified[active]
        roots[distinct] = fourth_root(p[distinct])
        inv_t = np.ones_like(p)
        for bit in bin(q // 2)[2:]:
            inv_t = inv_t * inv_t % p
            if bit == "1":
                inv_t = (inv_t + p * (inv_t & 1)) >> 1
        assert np.all(t * inv_t % p == 1)
        inv50 = (1 + p * inverse[p % 50]) // 50
        center = (2 * t - 5) * inv50 % p
        offset = ((t - 5 * inv_t) % p) * roots % p * inv50 % p
        assert np.array_equal(offset != 0, distinct)
        for sign in (-1, 1):
            j = (center + sign * offset) % p
            ell = (1 + 10 * j) % p
            # Recheck by the original quadratic, without square roots or inverses.
            k5 = (t * t % p - 4 * (ell * t % p) + 5 * (ell * ell % p) - 2) % p
            assert not np.any((5 + (t * t % p) * k5) % p)
            if sign == 1:
                strike(keep, j[distinct], p[distinct])
            else:
                strike(keep, j, p)
    assert (count, total) == prime_stats(bound)
    print(
        "Primes, split excluding 5, repeated split, inert hits, j mod 5",
        count,
        split,
        repeated,
        inert_hits,
        fifth[0],
    )
    return np.frombuffer(keep, dtype=np.uint8)


def odd_pairs(q, values):
    """Mark only requested N=1 mod 2^q, returning both ordinary and primitive bits."""
    period = 1 << q
    assert max(values) < (period // 2 - 1) ** 2
    slots = np.full(period // 4, -1, np.int32)
    for j, n in enumerate(values):
        assert n % period == 1 and slots[n // period] == -1
        slots[n // period] = j
    # Each 1 mod 8 residue has one odd root below 2^(q-2).
    root = np.zeros(period // 8, np.int32)
    block = 1 << 16
    for start in range(1, period // 4, 2 * block):
        x = np.arange(start, min(period // 4, start + 2 * block), 2, dtype=np.int64)
        root[x * x % period // 8] = x
    assert root.all()
    ordinary = np.zeros(len(values), np.uint8)
    primitive = ordinary.copy()
    visits = 0
    end = isqrt(max(values) // 8) + 1
    for start in range(1, end, 2 * block):
        y = np.arange(start, min(end, start + 2 * block), 2, dtype=np.int64)
        visits += len(y)
        vertical = 8 * y * y
        left = root[(1 - vertical) % period // 8].astype(np.int64)
        for x in (left, period // 2 - left):
            norms = x * x + vertical
            assert np.all(norms % period == 1)
            ok = norms < period * period // 4
            indices = slots[norms[ok] // period]
            hit = indices >= 0
            np.bitwise_xor.at(ordinary, indices[hit], 1)
            coprime = np.gcd(x[ok][hit], y[ok][hit]) == 1
            np.bitwise_xor.at(primitive, indices[hit][coprime], 1)
    return ordinary, primitive, visits


def sparse_x(vertical, q):
    """Lift all needed roots in one page using a Newton step for inverse roots."""
    assert 6 <= q <= 26
    mask = (1 << (q - 1)) - 1
    residue = (1 - vertical) & ((1 << q) - 1)
    inv = np.ones_like(residue)
    bits = 2
    while bits < q - 1:
        bits = min(2 * bits - 1, q - 1)
        correction = ((3 - residue * inv * inv) >> 1) & ((1 << bits) - 1)
        inv = (inv * correction) & ((1 << bits) - 1)
    first = residue * inv & mask
    return first, mask + 1 - first


def sparse_pairs(q, values):
    """Use page storage and the requested norms, with no table indexed by 2^q."""
    assert max(values) < ((1 << (q - 1)) - 1) ** 2
    order = np.argsort(values)
    target = np.array(values, np.int64)[order]
    assert np.all(np.diff(target) > 0)
    ordinary = np.zeros(len(values), np.uint8)
    primitive = ordinary.copy()
    end = isqrt(int(target[-1]) // 8) + 1
    block = 1 << 15
    for start in range(1, end, 2 * block):
        y = np.arange(start, min(start + 2 * block, end), 2, dtype=np.int64)
        vertical = 8 * y * y
        for x in sparse_x(vertical, q):
            norms = x * x + vertical
            assert np.all((norms - 1) & ((1 << q) - 1) == 0)
            within = (norms >= target[0]) & (norms <= target[-1])
            norms = norms[within]
            rank = np.searchsorted(target, norms)
            hit = target[rank] == norms
            indices = order[rank[hit]]
            np.bitwise_xor.at(ordinary, indices, 1)
            coprime = np.gcd(x[within][hit], y[within][hit]) == 1
            np.bitwise_xor.at(primitive, indices[coprime], 1)
    return ordinary, primitive


def compressed_bit(n):
    """Select the signed x class for n or 25n and check the triangular product."""
    root = {1: 11, 25: 9}[n % 64]
    index, residue = divmod(n - root * root - 8, 64)
    assert residue == 0
    answer = 0
    limit = isqrt(n) // 32 + 1
    for u in range(-limit, limit + 1):
        v = index - 16 * u * u - root * u
        if v >= 0:
            answer ^= int(isqrt(8 * v + 1) ** 2 == 8 * v + 1)
    return answer


def literal(n):
    raw = primitive = 0
    for y in range(1, isqrt(n // 8) + 1, 2):
        x = isqrt(n - 8 * y * y)
        if x * x + 8 * y * y == n:
            raw ^= 1
            primitive ^= int(gcd(x, y) == 1)
    return raw, primitive


def small_gaussian_control():
    """Include repeated prime factors and powers outside the quadratic family."""
    limit = 1 << 22
    tags = np.zeros(limit, np.uint8)
    for y in range(1, isqrt((limit - 1) // 16) + 1, 2):
        x = np.arange(1, isqrt(limit - 1 - 16 * y * y) + 1, 2)
        tags[x * x + 16 * y * y] |= 4 + 8 * (np.gcd(x, y) == 1).astype(np.uint8)
    # For N = 1 mod 16 with a primitive Gaussian pair, every y must be odd.
    assert np.count_nonzero(tags[1::16] & 8) == 61_689
    for y in range(2, isqrt((limit - 1) // 8) + 1, 2):
        x = np.arange(1, isqrt(limit - 1 - 8 * y * y) + 1, 2)
        norms = x * x + 8 * y * y
        assert not np.any(tags[norms[norms % 16 == 1]] & 8)
    for y in range(1, isqrt((limit - 1) // 8) + 1, 2):
        x = np.arange(1, isqrt(limit - 1 - 8 * y * y) + 1, 2)
        tags[x * x + 8 * y * y] ^= 1 + 2 * (np.gcd(x, y) == 1).astype(np.uint8)
    positions = 1 + 16 * np.flatnonzero(tags[1::16] >= 4)
    prime = np.array([bool(fmpz(n).is_prime()) for n in positions.tolist()])
    raw = (tags[positions] & 1) != 0
    primitive = (tags[positions] & 2) != 0
    assert np.all(raw[prime]) and np.all(primitive[prime])
    exceptional = positions[primitive & ~prime].tolist()
    assert exceptional == [4913, 912673, 1419857]
    assert all(fmpz(n).is_perfect_power() for n in exceptional)
    print(
        "Gaussian controls, primes, ordinary false hits, primitive exceptions",
        len(positions),
        int(prime.sum()),
        int((raw & ~prime).sum()),
        exceptional,
    )


def product_control(q, numbers, raw):
    """Multiply each subset polynomial by the square series before using psi."""
    t = 1 << (q // 2)
    period = t * t
    size = len(numbers)
    full = (1 << size) - 1
    rng = Random(q)
    masks = {full, 0, *(1 << j for j in range(size))}
    masks.update(rng.getrandbits(size) for _ in range(32))
    hits = sum(int(flag) << j for j, flag in enumerate(raw))
    masks.add(hits)
    assert hits.bit_count() == {14: 1, 16: 4}[q]
    for c in (9, 11):
        if c == 9:
            center = ((period - 5) ** 2 - 89) // 64
            shifts = [-(period // 64) * (2 * t - 5 - 50 * j) ** 2 for j in range(size)]
        else:
            center = (numbers[0] - 129) // 64
            shifts = [
                (period // 8) * (j * (2 * t - 5 - 25 * j) // 2) for j in range(size)
            ]
        limit = center - min(shifts)
        triangular = {center - s * (s + 1) // 2 for s in range(isqrt(2 * limit) + 1)}
        radius = isqrt(limit // 16) + 2
        kernel = [16 * u**2 + c * u for u in range(-radius, radius + 1)]
        rows = [
            {offset + h for h in kernel if offset + h <= center} for offset in shifts
        ]
        if c == 11:
            assert len(set().union(*rows)) == sum(map(len, rows))
            s_max = (isqrt(8 * limit + 1) - 1) // 2
            assert 2 * s_max + 1 < period // 4
        for mask in masks:
            product = set()
            for j, row in enumerate(rows):
                if mask & (1 << j):
                    product.symmetric_difference_update(row)
            assert len(product & triangular) % 2 == (mask & hits).bit_count() % 2
    print("q, masks checked with both products", q, len(masks))


def mask_control(numbers, raw, direct):
    """Exercise the random-half search with a shared vector of computed theta bits."""
    accepted = calls = total = 0
    rng = Random(20261219)
    screened = [i for i, n in enumerate(numbers) if gcd(n, 3 * 5 * 7 * 11 * 13) == 1]

    def answer(positions):
        nonlocal calls
        calls += 1
        return sum(int(raw[i]) for i in positions) % 2

    for start in range(0, len(screened), 13):
        group = screened[start : start + 13]
        if len(group) < 2:
            continue
        before = calls
        index = select(group, answer, rng)
        assert calls - before <= 1 + (len(group) - 1).bit_length()
        if sum(int(raw[i]) for i in group) % 2:
            assert index is not None and raw[index]
        if index is not None:
            n = numbers[index]
            success = pow(2, 5 * (n - 1) // 4, n) == n - 1
            assert success == direct[index]
            accepted += success
        total += 1
    return total, calls, accepted


def masked_floor(mean, squares):
    """Certify a two-moment lower bound for the 25-query search."""
    half = Fraction(1, 2)
    threshold = Fraction(13, 10)
    charge = Fraction(23, 80)
    switch = Fraction(30, 13)
    large = Fraction(10, 3)
    assert mean <= switch < large
    bounds = []
    for a, b, low, high in (
        (Fraction(41, 80), Fraction(23, 240), mean, switch),
        (Fraction(37, 112), Fraction(59, 1680), switch, large),
    ):
        assert a <= 10 * b
        for x in range(11):
            target = x * (a - b * (x - 1))
            assert target <= 4 * charge
            for f in range(4):
                n = x + f
                rate = Fraction(x, n) if n else Fraction(0)
                if n % 2 == 0:
                    rate *= 1 - half / (n + 1)
                assert rate >= target - charge * f
        # A concave quadratic takes its minimum at an endpoint.
        for mu in (low, high):
            bounds.append(mu * (a - b * threshold * mu) - charge * squares)
    bounds.append(Fraction(5, 6) * (large / (1 + threshold * large) - squares / 2))
    print("25-query lower estimates at endpoints", [float(b) for b in bounds])
    assert min(bounds) > half
    return min(bounds)


def reduced():
    """Check individual parity, the shared sweep, base two and direct primality."""
    tested = np.zeros(3, np.int64)
    mask_counts = np.zeros(3, np.int64)
    for q in range(12, 25, 2):
        t = 1 << (q // 2)
        first = next(i for i in range(1, 10, 2) if (3 - 4 * i * t + t * t) % 5 == 0)
        numbers = []
        for ell in range(first, t // 2, 10):
            a, ra = divmod(3 - 4 * ell * t + t * t, 5)
            b, rb = divmod(4 + 3 * ell * t - 2 * t * t, 5)
            assert not ra and not rb and b % 8 == 4
            n = a * a + b * b
            assert n % (2 << q) == 1 + (1 << q)
            assert 5 * (n - 1) == (t * t - 4 * ell * t + 5 * ell**2 - 2) * t * t
            assert 25 * n == (t * t - 5) ** 2 + t * t * (2 * t - 5 * ell) ** 2
            assert n < (t * t // 2 - 1) ** 2 and isqrt(n) ** 2 != n
            assert gcd(a, b) == gcd(5 * ell**2 - 4, 5 * ell - 2 * t)
            numbers.append(n)
        start = process_time()
        raw, primitive, visits = odd_pairs(q, numbers)
        after = process_time()
        sparse_raw, sparse_primitive = sparse_pairs(q, numbers)
        sparse_end = process_time()
        assert np.array_equal(raw, sparse_raw)
        assert np.array_equal(primitive, sparse_primitive)
        direct = [int(fmpz(n).is_prime()) for n in numbers]
        finished = process_time()
        assert np.array_equal(primitive, direct)
        assert np.all(raw >= primitive)
        tested += [len(numbers), int(raw.sum()), sum(direct)]
        mask_counts += mask_control(numbers, raw, direct)
        if q in (14, 16):
            assert first == 1
            product_control(q, numbers, raw)
        for j, n in enumerate(numbers):
            assert (pow(2, 5 * (n - 1) // 4, n) == n - 1) == direct[j]
            if q <= 18:
                assert literal(n) == (raw[j], primitive[j])
                assert compressed_bit(n) == raw[j]
                assert compressed_bit(25 * n) == raw[j]
        print(
            "q, labels, visits, raw, primes, table/sparse/direct ms",
            q,
            len(numbers),
            visits,
            int(raw.sum()),
            sum(direct),
            round(1000 * (after - start), 3),
            round(1000 * (sparse_end - after), 3),
            round(1000 * (finished - sparse_end), 3),
        )
    assert tuple(tested) == (407, 61, 54)
    print("Masks, answers, prime proposals on reduced grid", mask_counts)
    wheel = int(fmpz.primorial_ui(1000))
    proof_labels = proof_primes = 0
    for q in range(14, 79, 8):
        t = 1 << (q // 2)
        count = min(3000, (t // 2 + 8) // 10)
        live = screen(q, count, 1000)
        for j in range(count):
            n = label(t, j)
            assert bool(live[j]) == (gcd(wheel, n) == 1)
            prime = bool(fmpz(n).is_prime())
            assert (pow(2, 5 * (n - 1) // 4, n) == n - 1) == prime
            proof_labels += 1
            proof_primes += prime
    print("Proth controls, primes", proof_labels, proof_primes)
    assert (proof_labels, proof_primes) == (19749, 1015)


def model(count):
    """Use the integer-count bound for a single attempt on a uniformly chosen hit."""
    mean = LOW * count
    squares = 2 * square_rate() * count
    print("Mean floor, composite allowance", float(mean), float(squares))
    assert (count - 1).bit_length() == 24
    assert squares < Fraction(29986419, 10**9)
    masked_floor(mean, squares)
    for tolerance in (25, 30, 35, 40):
        second = Fraction(100 + tolerance, 100)
        r = ceil(mean * second)
        exact = mean * (2 * r - second * mean) / (r * (r + 1))
        ordinary = exact - squares / (r + 1)
        print(
            "Tolerance %, ordinary, primitive", tolerance, float(ordinary), float(exact)
        )
    assert ordinary > Fraction(1, 2)


def bounds():
    assert Q % 8 == 6 and pow(2, Q // 2, 5) == 3
    high = 1 + 10 * (SIZE - 1)
    assert high < 1 << 31 and 5 * high**2 - 4 < 1 << 63
    # The expressions in parentheses bound 5N / 2^(2q) at every j.
    assert (4 * high + 2).bit_length() + 64 < Q // 2
    low = (2 * Q * arb(2).log() - arb(5).log() + (1 - arb(2) ** -64).log()) / arb(
        10
    ).log()
    upper = (2 * Q * arb(2).log() - arb(5).log()) / arb(10).log()
    assert 100000000 < low < upper < 100000001
    print("All log10 N in", low, upper)


def prize():
    start = process_time()
    flags = screen(Q, SIZE, T)
    count = int(flags.sum())
    assert count == 15252215 and flags.argmax() == 3
    assert (
        digest(flags)
        == "0436d04605a331b718cf9b19e09c04ca849a3f9d6be33ed86c422e178ab111e6"
    )
    print("Survivors, first, SHA256", count, int(flags.argmax()), digest(flags))
    print("Sieve CPU seconds", process_time() - start)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 128
    ctx.threads = 1
    bounds()
    small_gaussian_control()
    reduced()
    model(prize())
