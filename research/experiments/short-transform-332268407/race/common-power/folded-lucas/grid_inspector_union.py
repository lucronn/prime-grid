"""Pooled quartic tests for a Boolean family with recoverable addresses."""

import resource
from hashlib import sha256
from itertools import combinations
from math import ceil, expm1, gcd, lcm, log, log1p, prod
from random import Random
from statistics import median
from time import process_time

import gmpy2 as g
from flint import arb, ctx, fmpz

from grid_inspector_transfer import TARGET
from grid_knownresidual import exponents
from grid_reuse_subset_audit import products

P = 82_589_933
ARCHIVE = (P,) + (2281,) * 4 + (3217,) + (23209,) * 4 + (44497,) * 2 + (132049,) * 2
K = 2220
A = (
    3203,
    4835,
    7901,
    251,
    1583,
    4781,
    131,
    467,
    305,
    215,
    131,
    6257,
    2243,
    425,
    221,
    1139,
    173,
    9977,
    5135,
    1205,
    329,
    845,
    173,
    2621,
    2261,
    3689,
    4853,
)
WEIGHTS = tuple(17 * a << (2 * i) for i, a in enumerate(A))
VARIABLE = tuple(1 + (v << K) for v in WEIGHTS)
COUNT = 1 << len(A)
YEAR_BITS = 8 * 320 * 10**9 * 365 * 86400


def fixed(mod):
    return prod(pow(2, p, mod) - 1 for p in ARCHIVE) % mod


def bounds():
    assert set(ARCHIVE) <= set(exponents())
    assert sum(ARCHIVE) == TARGET + 2
    assert min(ARCHIVE) >= K and P % 8 == 5
    assert all(p % 8 == 1 for p in ARCHIVE if p != P)
    assert fixed(17) == 14
    assert all(a % 2 == 1 for a in A) and len(A) == 27
    for prime in VARIABLE:
        assert prime % 17 == 1 and prime % 12 == 5
        assert (prime - 1) >> K < 1 << K
        assert g.powmod(3, (prime - 1) // 2, prime) == prime - 1
    assert len(set(VARIABLE)) == len(A)
    assert all(r % 8 == 1 for r in VARIABLE)
    ctx.prec = 2560
    lo = arb(sum(ARCHIVE)) + (1 - len(ARCHIVE) * arb(2) ** -K).log() / arb(2).log()
    hi = arb(sum(ARCHIVE)) + (1 - arb(2) ** -min(ARCHIVE)).log() / arb(2).log()
    extra = arb(prod(VARIABLE)).log() / arb(2).log()
    limits = []
    for offset in (0, extra):
        bottom = 12 + 4 * (lo + offset)
        upper = 12 + 4 * (hi + offset) + arb(2) ** -2400
        dims = []
        for scale in (1, arb(2).log() / arb(10).log()):
            lower = int((bottom * scale).floor().unique_fmpz())
            assert (upper * scale).floor().unique_fmpz() == lower
            dims.append(lower + 1)
        limits.append(tuple(dims))
    print("Extra bits", extra.str(15), "min/max bits and digits", limits)
    b, top = limits[0][0] - 1, limits[1][0]
    assert 5 * (P - 1) > top and top - 4 * (P - 1) < 2 * (P - 1)
    assert (4097**171 << 167) < (1 << (K + 12)) - 4097
    assert 4097**171 << 167 < (1 << 2220)
    assert K - 12 > 167 and P > 192
    assert b == 332_192_819 and top == 332_436_920
    print("Exponent squares", top - 2, "overhead", (top - 2) / (b - 1) - 1)
    return b, top


def screen():
    """Store masks for low subsets matching each complementary high subset."""
    split = 13
    width = 1 << split
    live = [(1 << width) - 1] * (COUNT // width)
    bits = [1 << j for j in range(width)]
    primes = [q for q in range(2, 4097) if fmpz(q).is_prime()]
    for q in primes:
        if q % 8 != 1:
            continue
        factors = [pow(r, 4, q) for r in VARIABLE]
        left = products(factors[:split], q, -pow(8 * fixed(q), 4, q) % q)
        right = products([pow(x, -1, q) for x in factors[split:]], q, 1)
        hit = [0] * q
        for t, bit in zip(left, bits, strict=True):
            hit[t] |= bit
        for i, t in enumerate(right):
            if hit[t]:
                live[i] &= ~hit[t]
    digest = sha256()
    for row in live:
        digest.update(row.to_bytes(width // 8, "little"))
    count = sum(row.bit_count() for row in live)
    assert count == 62_708_625
    assert (
        digest.hexdigest()
        == "bff19146e9d4ab1bbb28a48d38737fc4256eee36d11815d06e09969b62b2ab36"
    )
    print("Grid", COUNT, "live", count, "digest", digest.hexdigest())
    return count, prod(q / (q - 1) for q in primes)


def cost(b, top, count, lift):
    rate = lift / (top * log(2))
    half = ceil(log(0.5) / log1p(-rate))
    print("Rate, chance, model median", rate, -expm1(count * log1p(-rate)), half)
    for n in (half, count):
        print(
            "Product TB, full writes in years",
            b * n / 8e12,
            b * n * (top - 2) / YEAR_BITS,
        )
    assert half == 10_758_239
    distance = 4 * prod(VARIABLE).bit_length()
    assert distance == 244100
    lower = half * b * b / (top + half * distance / 2)
    print(
        "LCM lower bits, GB, write years",
        lower,
        lower / 8e9,
        lower * (b - 1) / YEAR_BITS,
    )
    assert lower * (b - 1) > 3.719 * YEAR_BITS
    capacity = 16 * 2**30 * 8
    batch = capacity * top // (b**2 - capacity * (distance // 2))
    assert batch == 488
    numerator = half * b**2 * (b - 1)
    denominator = (top + batch * (distance // 2)) * YEAR_BITS
    assert numerator > 12461 * denominator
    print("16 GiB limit, labels and write years", batch, numerator / denominator)
    print("Borrowed-rate years", half * (b - 1) * 0.006689922395263672 / (365 * 86400))


def pooled(labels, u, p, base, modulus):
    """Use a shared sign and a saved earlier state, including at nonunits."""
    x = g.powmod(base, 2048 * (u // p) ** 4 * p, modulus)
    y = g.powmod(x, p**3, modulus)
    hi = g.gcd(y + 1, modulus)
    lo = g.gcd(x + 1, modulus)
    assert hi % lo == 0
    return [n for n in labels if (y + 1) % n == 0], int(hi // lo)


def separate(labels, base):
    return [n for n in labels if g.powmod(base, (n - 1) // 2, n) == n - 1]


def reduced():
    # Distinct triples preserve the one exceptional prime and 17 conditions.
    aux = [1 + 136 * t for t in range(1, 46) if fmpz(1 + 136 * t).is_prime()]
    assert len(aux) == 10
    nlabels = primes = shared = cases = 0
    times = [[], []]
    for s in (107, 127):
        p = (1 << s) - 1
        assert fmpz(p).is_prime() and p % 17 != 1
        triples = list(combinations(aux, 3))
        for start in range(0, len(triples), 8):
            factors = triples[start : start + 8]
            u = p * prod(set().union(*factors))
            vs = [prod(row) for row in factors]
            assert all(4096 * v**4 + 1 < p**2 for v in vs)
            ns = [1 + (8 * p * v) ** 4 for v in vs]
            m = prod(ns)
            h = lcm(*ns)
            truth = [n for n in ns if fmpz(n).is_prime()]
            nlabels += len(ns)
            primes += len(truth)
            shared += int(h < m)
            for modulus in (m, h):
                for w in (0, 1, 2, ns[0]):
                    base = 3 * w * w
                    signs, selected = pooled(ns, u, p, base, modulus)
                    assert signs == [
                        n for n in ns if pow(base, 2048 * u**4, n) == n - 1
                    ]
                    assert signs == [n for n in truth if w % n]
                    expected = [
                        n for n in truth if w % n and pow(base, (n - 1) // p**3, n) != 1
                    ]
                    assert selected == prod(expected)
                    cases += 1
                # Explicitly drop the entire P-part on prime inputs.
                if truth:
                    base = pow(3, p**4, modulus)
                    signs, selected = pooled(ns, u, p, base, modulus)
                    assert set(truth) <= set(signs) and selected == 1
            if start == 0 or truth:
                for i in range(4):
                    t0 = process_time()
                    if i in (0, 3):
                        assert pooled(ns, u, p, 3, m) == (truth, prod(truth))
                        times[0].append(process_time() - t0)
                    else:
                        assert separate(ns, 3) == truth
                        times[1].append(process_time() - t0)
    print("Reduced", nlabels, primes, shared, cases)
    a, b = map(median, times)
    print("CPU seconds, 8 labels, pooled / separate and ratio", a, b, a / b)
    assert (nlabels, primes, shared, cases) == (240, 3, 15, 240)


def local_rates():
    """Count seed signs on small prime controls independently of order formulas."""
    # A small union containing 5, 7 and 37 exercises full and partial acceptance.
    u = 5 * 7 * 37
    tested = 0
    for a in (3, 10, 15, 16, 21, 28, 36, 37, 40):
        q = 1 + 4096 * a
        assert fmpz(q).is_prime()
        d = a // gcd(a, u**4)
        step = 2048 * u**4 % (q - 1)
        count = sum(pow(3 * w * w, step, q) == q - 1 for w in range(1, q))
        assert count in (0, (q - 1) // d)
        tested += q - 1
        if count:
            print("Local matches, q, d and count", q, d, count)
    assert tested == 843776
    print("Local nonzero seeds", tested)


WIDTH = 2 * K + 16 + 103
MOD = 1 << WIDTH


def decode(read_bit, k, base, variables):
    """Only ask for the first bit on which two possible products can differ."""
    size = len(variables)
    assert 4 * size - 5 <= k - 1 and size < k
    weights = [(r - 1) >> k for r in variables]
    first_offset = k + 14
    second_offset = 2 * k + 16
    coefficient = 4096 * pow(base, 4, MOD) % MOD
    constant = 1 + coefficient
    stop = 13 + size
    low = 1 + sum(read_bit(j) << j for j in range(12, stop))
    by_count = {pow(4097, h, 1 << stop): h for h in range(3)}
    if low not in by_count:
        return None
    h = by_count[low]
    if h == 0:
        return ()
    step = ((coefficient >> 12) * constant ** (h - 1)) << first_offset
    projected = constant**h
    counts = []
    for i, weight in enumerate(weights):
        at = first_offset + 2 * i
        if read_bit(at) != ((projected >> at) & 1):
            count = 1
        elif h == 2 and read_bit(at + 1) != ((projected >> (at + 1)) & 1):
            count = 2
        else:
            count = 0
        projected += step * count * weight
        counts.append(count)
    both = sum(1 << i for i, c in enumerate(counts) if c == 2)
    mixed = [i for i, c in enumerate(counts) if c == 1]
    if h == 1:
        return (sum(1 << i for i in mixed),)
    assert mixed
    xy = 1
    for r, count in zip(variables, counts, strict=True):
        xy = xy * pow(r, 4 * count, MOD) % MOD
    reference = constant * (1 + coefficient * xy)
    first = mixed[0]
    # Keep undecided positions on the left so every move preserves the sum.
    masks = [both | sum(1 << i for i in mixed), both]
    common = sum(w for i, w in enumerate(weights) if both >> i & 1)
    sums = [common + sum(weights[i] for i in mixed), common]
    for j in mixed[1:]:
        at = second_offset + 2 * (first + j)
        predicted = reference - (
            ((coefficient >> 12) * sums[0] * sums[1]) << second_offset
        )
        if read_bit(at) != ((predicted >> at) & 1):
            sums[0] -= weights[j]
            sums[1] += weights[j]
            masks[0] ^= 1 << j
            masks[1] |= 1 << j
    return tuple(sorted(masks))


def check_readout(w, indices, k, base, variables):
    reads = []

    def read_bit(j):
        reads.append(j)
        return (w >> j) & 1

    recovered = decode(read_bit, k, base, variables)
    assert recovered == (tuple(sorted(indices)) if len(indices) <= 2 else None)
    size = len(variables)
    limit = (size + 1, 2 * size + 1, 3 * size, size + 1)[len(indices)]
    assert len(reads) == len(set(reads)) == limit
    assert max(reads) < WIDTH


def readouts():
    rng = Random(833)
    cases = [(), (0,), (COUNT - 1,), (0, COUNT - 1, 1)]
    for i in range(27):
        cases.extend([(1 << i,), (0, 1 << i), (COUNT - 1, COUNT - 1 - (1 << i))])
        for j in range(i + 1, 27):
            cases.append((1 << i, 1 << j))
    for h in (1, 2, 3):
        cases.extend(tuple(rng.sample(range(COUNT), h)) for _ in range(240))
    # Check all configurations of the last four bits with the others fixed.
    for common in (0, (1 << 23) - 1):
        cases.extend(combinations((common + (i << 23) for i in range(16)), 2))
    base = fixed(MOD)
    for indices in cases:
        w = 1
        for mask in indices:
            v = base
            for i, r in enumerate(VARIABLE):
                if mask >> i & 1:
                    v = v * r % MOD
            w = w * (1 + pow(8 * v, 4, MOD)) % MOD
        check_readout(w, indices, K, base, VARIABLE)
    assert all(pow(4097, 1 << j, 1 << 40) != 1 for j in range(28))
    assert len(cases) == 1396
    print("Synthetic outputs decoded or overflowed", len(cases), "max bits", 81)


def end_to_end():
    """Recover real prime pairs from the shared power on two reduced cubes."""
    k = 8
    p = (1 << 127) - 1
    for coefficients in ((51, 69, 45), (21, 5, 1949)):
        rs = [1 + (17 * a << (k + 2 * i)) for i, a in enumerate(coefficients)]
        assert all(fmpz(r).is_prime() and r % 3 for r in rs)
        assert 4096 * prod(rs) ** 4 + 1 < p**2
        vs = products(rs, p, 1)
        ns = [1 + (8 * p * v) ** 4 for v in vs]
        truth = tuple(i for i, n in enumerate(ns) if fmpz(n).is_prime())
        assert len(truth) == 2
        for subset in (range(8), range(4), range(3)):
            selected = [ns[i] for i in subset]
            signs, w = pooled(selected, p * prod(rs), p, 3, lcm(*selected))
            expected = tuple(i for i in truth if i in subset)
            assert [ns[i] for i in expected] == signs and w == prod(signs)
            check_readout(w, expected, k, p, rs)
        print(
            "Reduced addresses and bit lengths",
            truth,
            [ns[i].bit_length() for i in truth],
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (11, 12))
    ctx.threads = 1
    start = process_time()
    cost(*bounds(), *screen())
    readouts()
    end_to_end()
    local_rates()
    reduced()
    print("CPU seconds", round(process_time() - start, 3))
