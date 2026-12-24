"""Exact 100-million-digit affine copies of the 13-prime grid and its magic square."""

from fractions import Fraction
from math import comb, expm1, factorial, gcd, log1p, prod
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz

from prime_thirteen_magic import FIRST, ROWS, STEP, divisor, magic, verify
from structure import primes_through


BASE = 10_000_019
EXPONENT = 14_223_720
DIGITS = 100_000_000
CUT = 1_000_000
PANEL = 65_536
INTERVAL = 10**50
CENTER = FIRST + 7 * STEP
SQUARE = magic(CENTER, STEP + 444, 3 * STEP)
CELLS = tuple(n for row in SQUARE for n in row)
GRID = tuple(FIRST + i * STEP + x for i in ROWS for x in range(-6, 7))


def direct():
    """Bracket every power that could give exactly the requested digit count."""
    fits = []
    for e in range(332_192_782, 332_192_787):
        bounds = []
        for mode in (g.RoundDown, g.RoundUp):
            with g.context(precision=256, round=mode):
                bounds.append([int(g.floor(g.log10(g.mul_2exp(g.mpfr(n), e) + 1)))
                               for n in (min(CELLS), max(CELLS))])
        assert bounds[0] == bounds[1]
        if e == 332_192_782:
            assert bounds[0][1] < DIGITS - 1
        if e == 332_192_786:
            assert bounds[0][0] > DIGITS - 1
        if bounds[0] == [DIGITS - 1] * 2:
            fits.append(e)
            hits = [n for n in CELLS if (n * pow(2, e, 15) + 1) % (3 if e % 2 else 5) == 0]
            assert hits
            print("Direct exponent, divisor, hits", e, 3 if e % 2 else 5, len(hits))
    assert fits == [332_192_783, 332_192_784, 332_192_785]


def multiplier(modulus):
    """Bracket 10^(D-8)/(F M) from both sides, rounding each operation out."""
    bounds = []
    for mode in (g.RoundDown, g.RoundUp):
        with g.context(precision=384, round=mode):
            power = g.mpfr(BASE) ** EXPONENT
            bounds.append((g.mpfr(10) ** (DIGITS - 8), power * g.mpfr(modulus)))
    with g.context(precision=384, round=g.RoundDown):
        lower = g.floor(bounds[0][0] / bounds[1][1])
    with g.context(precision=384, round=g.RoundUp):
        upper = g.floor(bounds[1][0] / bounds[0][1])
    assert BASE > 10**7 and 14 * EXPONENT > DIGITS
    assert lower == upper and lower > 10**49
    return lower + 1


def check_digits(slope, inverse, wheel, modulus):
    """Independently enclose each prefix with Arb, including the largest shift."""
    with ctx.workprec(384):
        unit = arb(10) ** (DIGITS - 8)
        factor = arb(BASE) ** EXPONENT / unit
        for n in set(GRID + CELLS):
            low = slope * n - inverse
            high = low + INTERVAL * modulus
            assert factor * arb(fmpz(int(low))) + 1 / unit > n
            assert factor * arb(fmpz(int(high))) + 1 / unit < n + 1
    digits = 10**24
    f = pow(BASE, EXPONENT, digits)
    print("Last 24 digit coefficients", f * slope % digits, (1 - f * inverse) % digits,
          f * wheel % digits)


def build(wheel, controls):
    """Represent N(n,t) as 1 + F (A n - r + W t), with F = BASE^EXPONENT."""
    assert divisor(BASE) is None
    modulus = wheel * prod(controls)
    scale = multiplier(modulus)
    f = pow(mpz(BASE), EXPONENT, modulus)
    inverse = pow(f, -1, modulus)
    slope = scale * modulus + inverse
    assert f * slope % modulus == f * inverse % modulus == 1
    check_digits(slope, inverse, wheel, modulus)
    # In units of F M the excess above the desired eight-digit prefix
    # is positive and below 2n + INTERVAL + 1, even at the last tested t.
    assert 2 * max(GRID + CELLS) + INTERVAL + 2 < scale - 1
    assert min(GRID + CELLS) >= 10**7 and max(GRID + CELLS) < 10**8
    assert all(gcd(n, wheel) == 1 for n in CELLS)
    assert {n for n in GRID if gcd(n, wheel) == 1} == {n for n in GRID if divisor(n) is None}
    rows = [[slope * n - inverse for n in row] for row in SQUARE]
    lines = rows + list(zip(*rows, strict=True))
    lines.extend([[rows[i][j] for i, j in enumerate(order)]
                  for order in ((0, 1, 2), (2, 1, 0))])
    assert all(sum(line) == 3 * rows[1][1] for line in lines)
    print("Ceiling of digit ratio", scale)
    print("Modulus bits, grid survivors, magic survivors", modulus.bit_length(),
          sum(divisor(n) is None for n in GRID), len(CELLS))
    return slope, inverse


def switches(sites, controls, wheel, slope, inverse):
    """Construct each switch by CRT, then check the actual affine formula mod p."""
    period = prod(controls)
    terms = []
    data = []
    for n, p in zip(sites, controls, strict=True):
        f = pow(BASE, EXPONENT, p)
        wp = int(wheel % p)
        other = period // p
        terms.append((-n * pow(f * wp * other, -1, p) * other) % period)
        data.append((p, f, wp, int(slope % p), int(inverse % p)))
    masks = list(range(512)) + [1 << i for i in range(9, len(sites))] + [(1 << len(sites)) - 1]
    for mask in masks:
        t = sum(term for j, term in enumerate(terms) if mask >> j & 1) % period
        for j, (p, f, wp, a, r) in enumerate(data):
            offset = (wp * t - r) % p
            hit = [n for n in sites if (1 + f * (a * n + offset)) % p == 0]
            assert hit == ([sites[j]] if mask >> j & 1 else [])
    print("Switch checks, first nine factors", len(masks), controls[:9])
    print("Center-only t", terms[0])
    return [terms[sites.index(n)] for n in CELLS]


def residues(primes, values):
    """Reduce several large coefficients with a common remainder tree."""
    if len(primes) <= 48:
        for p in primes:
            yield p, tuple(int(value % p) for value in values)
        return
    half = len(primes) // 2
    for group in (primes[:half], primes[half:]):
        modulus = prod(group, start=mpz(1))
        yield from residues(group, [value % modulus for value in values])


def product_tree(values):
    level = list(map(mpz, values))
    while len(level) > 1:
        if len(level) % 2:
            level.append(mpz(1))
        level = [level[i] * level[i+1] for i in range(0, len(level), 2)]
    return level[0]


def finite_bounds(primes, batch):
    """Rigorous survival bounds in the actual digit strip, without assuming independence."""
    assert product_tree(primes) == batch
    assert sum(10**16 // p + 1 for p in primes) < 10**16 // 20
    low, high = {}, {}
    precision = 10**24
    for m in (1, 8, 9, 41):
        # In the complete CRT period the survival fraction is exactly prod(1-m/p).
        numerator = product_tree(p - m for p in primes)
        floor = int(precision * numerator // batch)
        errors = [Fraction(comb(len(primes), j) * m**j, INTERVAL) for j in range(1, 9)]
        mean = Fraction(m, 20)
        low[m] = Fraction(floor, precision) - mean**8 / factorial(8) - sum(errors[:7])
        high[m] = Fraction(floor + 1, precision) + mean**9 / factorial(9) + sum(errors)
        print("Sites, complete period floor at 24 places, finite bounds", m, floor,
              float(low[m]), float(high[m]))
    assert low[41] > Fraction(12, 100)
    loss_min = 10**6 * (1 - high[9] / (low[1] * low[8]))
    loss_max = 10**6 * (1 - low[9] / (high[1] * high[8]))
    assert Fraction(245, 1000) < loss_min <= loss_max < Fraction(353, 1000)
    print("Finite relative decrease in ppm", float(loss_min), float(loss_max))


def check_periods():
    """Exhaust short partial periods and compare actual truncated sums to CRT counts."""
    primes = (11, 13, 17, 19, 23, 29, 31, 37, 41)
    for m in (1, 8, 9):
        for count, length in ((3, 11*13*17), (3, 11*13*17 + 79), (9, 1027)):
            group = primes[:count]
            hits = [sum((k + i) % p < m for i, p in enumerate(group)) for k in range(length)]
            moments = [sum(comb(h, j) for h in hits) for j in range(9)]
            # A separate multiplication of the elementary symmetric polynomial.
            expected = [Fraction(1)] + [Fraction(0)] * 8
            for p in group:
                for j in range(8, 0, -1):
                    expected[j] += Fraction(m, p) * expected[j-1]
            for j in range(9):
                assert abs(moments[j] - length * expected[j]) <= comb(count, j) * m**j
            lower = sum((-1)**j * moments[j] for j in range(8))
            assert lower <= hits.count(0) <= lower + moments[8]
            if length == prod(group):
                assert hits.count(0) == prod(p - m for p in group)


def predict(primes, modulus, slope, inverse):
    """Use t = k times the entire switch period. One possible hit per cell and p."""
    started = process_time()
    batch = g.primorial(2 * CUT) // g.primorial(primes[0] - 1)
    negative_step = -pow(modulus, -1, batch)
    base = pow(mpz(BASE), -EXPONENT, batch)
    affine = (negative_step * slope % batch, negative_step * (base - inverse) % batch)
    survived = [bytearray([1]) * (2 * PANEL) for n in CELLS]
    hits = 0
    for p, (a, b) in residues(primes, affine):
        for n, flags in zip(CELLS, survived, strict=True):
            k = (a * n + b) % p
            if k < 2 * PANEL:
                flags[k] = 0
                hits += 1
    print("Additional primes, strikes, sieve CPU", len(primes), hits, process_time() - started)
    assert g.gcd(slope, batch) == 1
    print("Full-period relative change", expm1(sum(log1p(-8 / ((p-8) * (p-1))) for p in primes)))
    finite_bounds(primes, batch)
    check_periods()

    # Independently solve the original congruence with a separate inverse per p.
    check = [bytearray([1]) * (2 * PANEL) for n in CELLS]
    targets = np.empty((len(primes), len(CELLS)), dtype=np.int32)
    count = 0
    for row, (p, (a, r, m)) in enumerate(residues(primes, (slope, inverse, modulus))):
        power = pow(BASE, EXPONENT, p)
        step = pow(power * m, -1, p)
        for col, n in enumerate(CELLS):
            k = (-(1 + power * (a * n - r)) * step) % p
            targets[row, col] = k
            if k < 2 * PANEL:
                assert (1 + power * (a * n - r + k * m)) % p == 0
                check[col][k] = 0
                count += 1
    assert check == survived and hits == count
    first = next(i for i in range(2 * PANEL) if all(row[i] for row in survived))
    primorial = g.primorial(2 * CUT)
    factor = pow(mpz(BASE), EXPONENT, primorial)
    for k in (0, first):
        divisors = [g.gcd(1 + factor * (slope * n - inverse + k * modulus), primorial)
                    for n in CELLS]
        assert [int(d == 1) for d in divisors] == [row[k] for row in survived]
        print("Shift, primorial gcds", k, *divisors)
    for start in (0, PANEL):
        indices = range(start, start + PANEL)
        selected = [i for i in indices if all(row[i] for j, row in enumerate(survived) if j != 4)]
        center = survived[4]
        kept = sum(center[i] for i in selected)
        total = sum(center[i] for i in indices)
        print("Panel, centers, selected, both, rates, ratio", start, total, len(selected),
              kept, total / PANEL, kept / len(selected), (kept * PANEL) / (total * len(selected)))
    return targets


def viewer(primes, period, terms, targets, limit=32):
    """Find the first clean k per mask, then check each actual t using integer residues."""
    masks = range(512)
    sums = [sum(term for i, term in enumerate(terms) if mask >> i & 1) for mask in masks]
    wraps = np.array([total // period for total in sums], dtype=np.int32)
    blocked = np.zeros((512, limit + 1), dtype=bool)
    for start in range(0, len(primes), 1024):
        group = primes[start:start+1024]
        moduli = np.array(group, dtype=np.int32)
        # t/U = k + sum(terms/U) - wraps. Build the 512 subset sums by doubling.
        offsets = np.zeros((512, len(group)), dtype=np.int32)
        inverses = [pow(period, -1, p) for p in group]
        for i, term in enumerate(terms):
            add = np.array([term * inv % p for inv, p in zip(inverses, group, strict=True)],
                           dtype=np.int32)
            half = 1 << i
            offsets[half:2*half] = offsets[:half] + add
        offsets -= wraps[:, None]
        offsets %= moduli
        for strikes in targets[start:start+len(group)].T:
            delta = strikes - offsets
            # Reduce to [0,p) before testing the positive k interval.
            delta += (delta < 0) * moduli
            row, col = np.nonzero((delta > 0) & (delta <= limit))
            blocked[row, delta[row, col]] = True
    assert (~blocked[:, 1:]).any(axis=1).all()
    choices = np.argmax(~blocked[:, 1:], axis=1) + 1
    shifts = [mpz(total % period + int(k) * period) for total, k in zip(sums, choices, strict=True)]
    for p, strikes in zip(primes, targets, strict=True):
        forbidden = {k * period % p for k in strikes.tolist()}
        assert all(t % p not in forbidden for t in shifts)
    print("Viewer k histogram", np.bincount(choices).tolist())
    if limit == 32:
        assert max(choices) < 10
        print("Viewer k", "".join(str(k) for k in choices))
    else:
        print("Linked k in hex", bytes(choices.astype(np.uint8)).hex())
    return shifts


def linked_grid(primes, sites, wheel, period, slope, inverse, terms):
    """Keep all 41 prime positions on the same shift, except for deliberate strikes."""
    modulus = wheel * period
    targets = np.empty((len(primes), len(sites)), dtype=np.int32)
    for j, (p, (a, r, m)) in enumerate(residues(primes, (slope, inverse, modulus))):
        f = pow(BASE, EXPONENT, p)
        step = pow(f * m, -1, p)
        targets[j] = [(-(1 + f * (a * n - r)) * step) % p for n in sites]
        assert len(set(targets[j])) == len(sites)
    shifts = viewer(primes, period, terms, targets, limit=128)
    assert 3 * (2 * CENTER + 130) < multiplier(modulus) - 1
    primorial = g.primorial(2 * CUT)
    power = pow(mpz(BASE), EXPONENT, primorial)
    grid_factors = [divisor(n) for n in GRID]
    assert grid_factors.count(None) == 35 and set(GRID) & set(CELLS) == set(CELLS[2:7:2])
    assert set(sites) == set(CELLS) | {n for n in GRID if divisor(n) is None}
    suffix = pow(BASE, EXPONENT, 10**24)
    assert wheel % 10**8 == 0 and wheel % g.primorial(CUT) == 0
    for mask in (0, 1 << 4):
        t = shifts[mask]
        digits = {n: slope * n - inverse + wheel * t for n in set(GRID + CELLS)}
        line = [digits[FIRST + i * STEP] for i in ROWS]
        assert all(b - a == STEP * slope for a, b in zip(line, line[1:]))
        assert all((1 + suffix * digits[n]) % 10**8 == n for n in digits)
        square = [[digits[n] for n in row] for row in SQUARE]
        lines = square + list(zip(*square, strict=True))
        lines.extend([[square[i][j] for i, j in enumerate(order)]
                      for order in ((0, 1, 2), (2, 1, 0))])
        assert {sum(row) for row in lines} == {3 * digits[CENTER]}
        for n in sites:
            expected = 1_000_003 if mask and n == CENTER else 1
            assert g.gcd(1 + power * digits[n], primorial) == expected
        for n, p in zip(GRID, grid_factors, strict=True):
            if p:
                assert (1 + power * digits[n]) % p == 0
        print("Linked mask, k, center suffix", mask, t // period,
              (1 + suffix * digits[CENTER]) % 10**24)
    return shifts


def matched_grids(primes, sites, modulus, slope, inverse):
    """Two translations of one progression with opposite outcomes at the next prime."""
    q, block = 2_000_003, 10**16
    assert primes[-1] <= 2 * CUT and q == g.next_prime(2 * CUT)
    assert divisor(q) is None and all(divisor(p) for p in range(2 * CUT + 1, q))
    f = pow(BASE, EXPONENT, q)
    stride = int(modulus * block % q)
    u = int(-slope * pow(stride, -1, q) % q)
    adjusted = slope + modulus * block * u
    assert adjusted % q == 0 and modulus % 10**8 == 0
    intercept = int((1 + f * (6 * modulus - inverse)) % q)
    assert (u, intercept, f * stride % q) == (1_748_629, 217_285, 1_150_898)
    print("Matched slope coefficient, raw intercept and step mod q", u, intercept, f * stride % q)
    # Since FM times the bound below is less than T / 10^16, even the
    # line sum starts with its seed sum followed by sixteen zeroes.
    limit = 2 * max(GRID) + 1 + block * u * max(GRID) + 6 + block * q * 128
    assert 3 * limit * block < multiplier(modulus) - 1
    assert max(GRID) == max(GRID + CELLS)
    primorial = g.primorial(2 * CUT)
    factor = pow(mpz(BASE), EXPONENT, primorial)
    suffix = pow(BASE, EXPONENT, 10**24)
    results = []
    for target, translation in ((1, 8_471_891), (0, 22_783_424)):
        v = (target - intercept) * pow(f * stride, -1, q) % q
        start = 6 + block * v
        delta = block * q
        blocked = bytearray(128)
        inputs = (adjusted, start * modulus - inverse, delta * modulus)
        for p, (a, b, step) in residues(primes, inputs):
            power = pow(BASE, EXPONENT, p)
            neg = -pow(power * step, -1, p)
            for n in sites:
                j = (1 + power * (a * n + b)) * neg % p
                if j < len(blocked):
                    blocked[j] = 1
        j = blocked.index(0)
        k = start + delta * j
        assert k == 6 + block * translation
        constant = k * modulus - inverse
        product = mpz(1)
        for n in sites:
            product = product * (1 + factor * (adjusted * n + constant)) % primorial
        assert g.gcd(product, primorial) == 1
        for n in set(GRID + CELLS):
            value = adjusted * n + constant
            baseline = slope * n - inverse + 6 * modulus
            assert (1 + f * value) % q == target
            assert (value - baseline) % 10**24 == 0
        with ctx.workprec(384):
            ratio = arb(BASE) ** EXPONENT / arb(10) ** (DIGITS - 24)
            one = arb(10) ** (24 - DIGITS)
            for n in set(GRID + CELLS):
                prefix = ratio * arb(fmpz(int(adjusted * n + constant))) + one
                assert n * block < prefix < n * block + 1
                if n == CENTER:
                    assert 3 * n * block < 3 * prefix < 3 * n * block + 1
        center_tail = (1 + suffix * (adjusted * CENTER + constant)) % 10**24
        results.append((k, center_tail))
        print("Matched target, v, j, k, last 24", target, v, j, k, center_tail)
    assert results[0][0] != results[1][0] and results[0][1] == results[1][1]
    return u, results


def main():
    direct()
    small = primes_through(2 * CUT)
    boundary = sum(p <= CUT for p in small)
    assert boundary == 78_498
    wheel = g.primorial(CUT) * 10**8
    assert all(wheel % prod(small[i:min(i + 256, boundary)]) == 0
               for i in range(0, boundary, 256))
    sites = (CENTER,) + tuple(n for n in CELLS if n != CENTER)
    extra = {n for n in GRID if divisor(n) is None} - verify(SQUARE)
    sites += tuple(sorted(extra))
    assert len(sites) == 41 and max(sites) - min(sites) < CUT
    controls = small[boundary:boundary + len(sites)]
    slope, inverse = build(wheel, controls)
    terms = switches(sites, controls, wheel, slope, inverse)
    primes = small[boundary + len(sites):]
    targets = predict(primes, wheel * prod(controls), slope, inverse)
    viewer(primes, prod(controls), terms, targets)
    linked_grid(primes, sites, wheel, prod(controls), slope, inverse, terms)
    matched_grids(primes, sites, wheel * prod(controls), slope, inverse)


if __name__ == "__main__":
    main()
