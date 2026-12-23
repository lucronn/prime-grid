"""Shared signs, one exponent and signed prefixes for powered Gaussian quartets."""
from collections import Counter
from math import comb, lcm
from time import process_time

import numpy as np
from flint import acb, arb, ctx, fmpz
from gmpy2 import mpz, powmod

from grid_affine_word_twist import J, K, M, SIDE, RATE, YEAR, factors
from grid_affine_word_twist_proof import UNITS, gaussian_power, target
from grid_parallel_sqactual import gaussian
from grid_strip_holdout import small_primes


SCALE = 1 << 104
HALF = SIDE // 2
# Histogram checked by grid_affine_word_twist.py against its fixed 42-bit mask.
SURVIVORS = (18882, 155820, 478353, 652361, 332984)
MIN_LOG_N = 332_196_514
MAX_BITS_N = 332_203_559
MIN_LOG_E = MIN_LOG_N-J-2
MAX_LOG_E = MAX_BITS_N-J-3
MAX_LOG_RADIUS = 166_101_780
GCD_BITS = MAX_LOG_RADIUS-K*M+1


def lowbit(x):
    assert x
    return (x & -x).bit_length()-1


def arm(a, b, p):
    """Enclose the normalized real power and two phase coordinates at 104 bits."""
    exponent = int((M*arb(p).log()/arb(2).log()).floor().unique_fmpz())
    mantissa = arb(p)**M * arb(2)**(104-exponent)
    unit = acb(a, b)**M / (arb(p)**(M//2))

    def fixed(value):
        return int(value.floor().unique_fmpz())

    high = fixed(mantissa)
    assert SCALE <= high < 2*SCALE
    return high, fixed(abs(unit.real)*SCALE), fixed(abs(unit.imag)*SCALE), a, b


def separation():
    data = factors().tolist()
    for i, expected in [(0, MIN_LOG_N), (HALF-1, MAX_BITS_N-1)]:
        leading = (data[i][2]*data[HALF+i][2]) << (2*K)
        bits = M*arb(leading).log()/arb(2).log()
        assert expected+arb(1)/2 < bits < expected+arb(3)/4
    assert 2*MAX_LOG_RADIUS == MAX_BITS_N+1

    arms = [arm(*row) for row in data]
    gap = SCALE*SCALE
    spreads = Counter()
    smallest, largest = 26, 0
    leading_words = np.empty((HALF, HALF), dtype=np.uint64)
    for i, (p, x, y, a, b) in enumerate(arms[:HALF]):
        words = []
        for q, u, v, c, d in arms[HALF:]:
            scaled = p*q
            words.append(scaled >> (scaled.bit_length()-64))
            left, right = x*v, y*u
            gap = min(gap, left, right, abs(left-right))
            plus, minus = lowbit(a*d+b*c), lowbit(a*d-b*c)
            smallest = min(smallest, plus, minus)
            largest = max(largest, plus, minus)
            spreads[abs(plus-minus)] += 1
        leading_words[i] = words

    ordered = leading_words.ravel()
    ordered.sort()
    adjacent = int(np.diff(ordered).min())
    circular = 2*int(ordered[0])-int(ordered[-1])
    assert min(adjacent, circular)-4 > 1 << 19
    assert gap-4*SCALE > SCALE*SCALE >> 22
    assert sum(spreads.values()) == HALF**2 and max(spreads) <= J+1
    assert (smallest, largest) == (1, 23) and largest-smallest <= J+1
    print("Mantissa gaps, internal and wrap", adjacent, circular)
    print("Phase half-gap numerator at 208 bits", gap)
    print("Imaginary valuation range over all products", smallest, largest)
    print("Quartet valuation spreads", sorted(spreads.items()))


def accounting():
    """Charge only formal exponents, then charge conventional LCM widths."""
    radius_tail = MAX_LOG_RADIUS-J-1
    per_product = MIN_LOG_E-1024-46-1
    per_label = MIN_LOG_E-1024-(MAX_LOG_RADIUS+20)-1
    years = 8*RATE*YEAR
    print("Common signed tail length, product and label lower counts",
          radius_tail, per_product, per_label)
    assert sum(SURVIVORS) == HALF**2
    assert sum(i*n for i, n in enumerate(SURVIVORS)) == 4_401_545
    common_bounds = {}
    for size in (2, 3, 4):
        loss = comb(size, 2)*GCD_BITS
        common_log = size*MIN_LOG_E-(size-1)*(K*M-J-1)-loss
        width = size*MIN_LOG_N-loss
        common_bounds[size] = common_log
        print("Group size, lower log common exponent, lower width, write ratio",
              size, common_log, width, common_log*width/(size*MAX_BITS_N*MAX_LOG_E))
    for count in (3_078_175, 4_401_545):
        forced = next(size for size in range(1, 5)
                      if sum(min(size, i)*n for i, n in enumerate(SURVIVORS)) >= count)
        bits = count*MIN_LOG_N
        print("One power, labels, forced group size, product bits, write years",
              count, forced, bits, bits*common_bounds[forced]/years)
        bits_per_isolated_label = common_bounds[forced]*MIN_LOG_N
        print("One-year isolated count limit, common/isolated write ratio",
              int(years//bits_per_isolated_label), bits_per_isolated_label/(MAX_BITS_N*MAX_LOG_E))
    for count in (2_220_391, 3_078_175, 4_401_545):
        remaining = count
        groups = pairs = 0
        for size in range(4, 0, -1):
            take = min(remaining, size*SURVIVORS[size])
            full, rest = divmod(take, size)
            groups += full+int(rest > 0)
            pairs += full*comb(size, 2)+comb(rest, 2)
            remaining -= take
        assert remaining == 0
        lower = count*per_label+groups*(per_product-per_label)
        upper = count*radius_tail+groups*(MAX_LOG_E-radius_tail)
        dense = count*MIN_LOG_N*per_product-pairs*GCD_BITS*(per_product-per_label)
        print("Labels, minimum occupied products, maximum pairs", count, groups, pairs)
        print("Formal lower, constructive upper, maximum step gain",
              lower, upper, count*MAX_LOG_E/lower)
        print("Single-width and LCM-width write years", lower*MIN_LOG_N/years, dense/years)


def signed_tail(value, delta, length, n):
    """Each suffix bit squares the residue and optionally multiplies by 3 or 1/3."""
    assert abs(delta) < 1 << length and n % 3 == 2
    value = value % n
    for bit in format(abs(delta), f"0{length}b"):
        value = value*value % n
        if bit == "1":
            if delta < 0:
                value = (value+(value % 3)*n)//3
            else:
                value = (3*value) % n
    return value


def accepted(value, x, y, k, m, u, v, multiple):
    """Compare with the prescribed Gaussian digit raised to the same multiple."""
    assert lowbit(multiple) <= m.bit_length()
    r, unit = target(x, y, k, m)
    position = (r+m*UNITS.index(unit))*multiple % (4*m)
    index, r = divmod(position, m)
    a, b = gaussian_power(x << k, y << k, r)
    c, d = UNITS[index]
    real, imag = a*c-b*d, b*c+a*d
    value = int(value)
    n = u*u+v*v
    return ((value-real)*u-imag*v) % n == 0 and ((value-real)*v+imag*u) % n == 0


def reduced(k, m, left, right, *, join_groups=False):
    assert max(left)*max(right) < 1 << k
    counts = Counter()
    written = Counter()
    combined = []
    for p in left:
        for q in right:
            a, b = gaussian(p)
            c, d = gaussian(q)
            center = (p*q << (2*k))**m
            length = (center.bit_length()+1)//2 - m.bit_length()
            prefix, rem = divmod(center, (4*m) << length)
            assert prefix > 0 and rem == 0
            cells = []
            for h, t in ((b, d), (b, -d), (-b, d), (-b, -d)):
                x, y = a*c-h*t, a*t+h*c
                real, imag = gaussian_power(x << k, y << k, m)
                u, v = 1-imag, real
                n = u*u+v*v
                exponent, rem = divmod(n-1, 4*m)
                assert rem == 0 and n % 12 == 5
                cells.append((x, y, u, v, n, exponent))

            modulus = lcm(*(n for _, _, _, _, n, _ in cells))
            common = lcm(*(e for *_, e in cells))
            use_common = all(lowbit(common//e) <= m.bit_length() for *_, e in cells)
            shared = powmod(3, prefix, modulus)
            written["prefix"] += (prefix.bit_length()-1)*modulus.bit_length()
            if use_common:
                joint = powmod(3, common, modulus)
                counts["common groups"] += 1
            for x, y, u, v, n, e in cells:
                truth = bool(fmpz(n).is_prime())
                direct = powmod(3, e, n)
                delta = e-(prefix << length)
                result = signed_tail(shared, delta, length, mpz(n))
                assert result == direct
                assert accepted(result, x, y, k, m, u, v, 1) == truth
                written["prefix"] += length*n.bit_length()
                written["separate"] += (e.bit_length()-1)*n.bit_length()
                counts["labels"] += 1
                counts["primes"] += truth
                if join_groups:
                    combined.append((x, y, u, v, n, e, truth))
                if use_common:
                    power = common//e
                    assert joint % n == powmod(direct, power, n)
                    assert accepted(joint % n, x, y, k, m, u, v, power) == truth
                    counts["common primes"] += truth
                    counts["even multipliers"] += int(power % 2 == 0)
                    counts["boundary primes"] += int(truth and lowbit(power) == m.bit_length())
    print("k, m, groups", k, m, len(left)*len(right), counts)
    print("Writes in bits", written, "ratio", written["prefix"]/written["separate"])
    if join_groups:
        modulus = lcm(*(n for _, _, _, _, n, _, _ in combined))
        common = lcm(*(e for *_, e, _truth in combined))
        joint = powmod(3, common, modulus)
        for x, y, u, v, n, e, truth in combined:
            assert accepted(joint % n, x, y, k, m, u, v, common//e) == truth
        print("Across products, labels, exponent bits, modulus bits",
              len(combined), common.bit_length(), modulus.bit_length())
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    separation()
    accounting()
    print("Full-grid bound CPU seconds", round(process_time()-start, 3))
    primes = [p for p in small_primes(1024) if p % 4 == 1]
    reduced(16, 16, primes[:12], primes[12:24])
    reduced(13, 32, primes[:4], primes[4:8])
    for k, m, right in ((15, 16, [13, 29, 53, 4933]), (17, 32, [15661])):
        # Selected prime controls at the maximum allowed valuation of a multiple.
        counts = reduced(k, m, [5], right, join_groups=len(right)>1)
        assert counts["boundary primes"] >= 1
    print("Total CPU seconds", round(process_time()-start, 3))
