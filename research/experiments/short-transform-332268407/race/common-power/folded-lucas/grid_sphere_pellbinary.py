"""Parity of arbitrary-phase Pell projections, trades and precision bounds."""
from collections import Counter
from functools import lru_cache
from itertools import permutations
from math import isqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_sphere_lucas import certify
from grid_sphere_pellfilter import sphere
from grid_sphere_scalefold import unit
from grid_strip_holdout import small_primes
from grid_translate_family import B, R


def signed(x, modulus):
    return (x if x % 4 == 1 else -x) % modulus


def solve_filter(h):
    """Solve all (phase, z) conditions at once by adding one shift at a time."""
    modulus = 1 << h
    width = modulus//4
    period = modulus//8
    columns = [0]*width
    target = 0
    x, y = 1, 0
    for phase in range(period):
        multiplier = signed(x, modulus)
        for z in range(1, modulus, 4):
            bit = 1 << (phase*width+z//4)
            columns[(z*multiplier % modulus)//4] |= bit
            if z % (modulus//2) == 1:
                target |= bit
        x, y = (3*x+4*y) % modulus, (2*x+3*y) % modulus

    basis = {}

    def eliminate(vector, rule):
        while vector and vector.bit_length() in basis:
            pivot, choice = basis[vector.bit_length()]
            vector ^= pivot
            rule ^= choice
        return vector, rule

    mask = (1 << width)-1
    result = 0
    for shift in range(period):
        for index, column in enumerate(columns):
            vector, rule = eliminate(column, 1 << (shift*width+index))
            if vector:
                basis[vector.bit_length()] = vector, rule
        target, result = eliminate(target, result)
        if not target:
            weights = [(result >> (i*width)) & mask for i in range(shift+1)]
            print("h, period, first prefix, rank, selected cells", h, period,
                  len(weights), len(basis), result.bit_count())
            return weights
        # Rotate the phase coordinate, leaving z fixed.
        columns = [(v >> width) | ((v & mask) << (width*(period-1))) for v in columns]
    raise AssertionError("No parity rule at this precision")


def filter_control(h, labels):
    """Check the solution on every formal input and on literal wedge points."""
    modulus = 1 << h
    weights = solve_filter(h)

    def project(x, y):
        total = 0
        for selection in weights:
            total ^= (selection >> (signed(x, modulus)//4)) & 1
            x, y = (3*x+4*y) % modulus, (2*x+3*y) % modulus
        return total

    for t in range(modulus//8):
        a, b = unit(t, modulus)
        for z in range(1, modulus, 4):
            assert project(a*z, b*z) == (z % (modulus//2) == 1)

    rows = sphere(h-1)
    by_column = Counter()
    truth = Counter()
    for z, points in rows:
        n = (1 << (2*h-1))-z*z
        factors = fmpz(n).factor()
        truth[z % (modulus//2)] += int(len(factors) == 1)
        labels[n] = int(len(factors) == 1 and factors[0][1] == 1)
        for x, y in points:
            # A different starting position for each representative.
            a, b = unit((3*x+7*y) % (modulus//8), modulus)
            u, v = a*x+2*b*y, a*y+b*x
            for c in range(1, modulus//2, 4):
                scale = pow(c, -1, modulus)
                by_column[c] ^= project(scale*u, scale*v)
    assert all(by_column[c] == truth[c] % 2 for c in range(1, modulus//2, 4))
    if h >= 9:
        r = h-3
        for c in (1, 3):
            count = sum(certify(r, 2, j) for j in range(-5, 6, 2)
                        if j % 4 == c and (1+(j << r)) % 3)
            assert count % 2 == by_column[1+(c << r)]
    return len(rows), sum(len(points) for z, points in rows)


def grid_trade(labels):
    """Match exact horizontal counts of two different pairs of viewer primes."""
    h, k = 13, 14
    modulus = 1 << h
    period = modulus//8
    q = 1 << ((h-1)//2)
    block = period//q
    # Offsets in order of the subset of shifts 0 and 1, encoded as a bit mask.
    zs = [19457, -22015, -6143, 17921]
    c = zs[0] % modulus
    assert [z % modulus for z in zs] == [(c-8*q*i) % modulus for i in range(4)]
    assert [z % (modulus//2) == c for z in zs] == [True, False, False, False]
    steps = []
    for offset in (0, 1):
        a, b = unit(1+offset, modulus)
        x = unit(q, modulus)[1]
        slope = (2*b*x*pow(a, -1, modulus) % modulus)//(8*q)
        step = next(d for d in range(block) if slope*d % block == 1 << offset)
        steps.append(step)

    trajectories = []
    for index, z in enumerate(zs):
        n = (2 << (2*k))-z*z
        assert z % 4 == 1 and z % 3 and fmpz(n).is_prime()
        labels[n] = 1
        phase = 1+q*sum(d for i, d in enumerate(steps) if index & (1 << i))
        row, col = divmod(LAST-n, WIDTH)
        print("Trade z, prime, upper pixel, phase", z, n, (col, row), phase)
        a, b = unit(phase, modulus)
        x = (z*a+(2*b << k)) % modulus
        y = (z*b+(a << k)) % modulus
        values = []
        for _ in range(period):
            values.append(signed(x, modulus))
            x, y = (3*x+4*y) % modulus, (2*x+3*y) % modulus
        trajectories.append(values)
    hits = []
    for i, (a, b, c, d) in enumerate(zip(*trajectories)):
        if sorted((a, d)) == sorted((b, c)):
            hits.append(i)
    assert all(i in hits for i in range(period) if i % block in (0, 1))
    print("Steps, matching shifts, residues mod block", steps, len(hits),
          sorted({i % block for i in hits}))


def screening():
    """Use exactly one bad residue at three and two at each listed split prime."""
    primes = (3,)+tuple(p for p in small_primes(65535) if p % 8 in (1, 7))

    @lru_cache(None)
    def bounds(length):
        low, high = [length], [length]
        for index, p in enumerate(primes):
            if p > length:
                break
            count = 1 if p == 3 else 2
            smaller = bounds(length//p)[0]
            bigger = bounds((length+p-1)//p)[1]
            removed_low = count*smaller[index] if index < len(smaller) else 0
            removed_high = count*bigger[min(index, len(bigger)-1)]
            low.append(max(0, low[-1]-removed_high))
            high.append(high[-1]-removed_low)
            assert 0 <= low[-1] <= high[-1]
            if not low[-1]:
                break
        return low, high

    for length in range(3, 221):
        low, high = bounds(length)
        for base in (0, length, 2323):
            pool = set(range(base, base+length))
            for i, p in enumerate(primes[:len(low)-1]):
                pool = {v for v in pool if v % p != 0 and (p == 3 or v % p != 1)}
                assert low[i+1] <= len(pool) <= high[i+1]
    length = isqrt(2 << (2*B))//4-1
    low, high = bounds(length)
    assert len(low) == len(primes)+1
    print("Progression length, screened lower/upper", length, low[-1], high[-1])
    assert low[-1] > 1_290_000
    bounds.cache_clear()


def lowbit(x):
    return x & -x


def mass_bound(count):
    total = count
    step = 1
    while 2*step <= count:
        total += step*(count//(2*step))
        step *= 2
    return total


def translate(shifts):
    """Choose a low-density child in each nested dyadic partition."""
    active = list(shifts)
    step, offset = 1, 0
    while active:
        left = [v for v in active if (v+offset) % (2*step) == 0]
        if 2*len(left) <= len(active):
            active = left
        else:
            active = [v for v in active if (v+offset) % (2*step)]
            offset += step
        step *= 2
    moved = [i+offset for i in shifts]
    assert all(moved)
    assert sum(map(lowbit, moved)) <= mass_bound(len(shifts))
    return moved


def order_of_sum(exponents):
    """Order at t=0 of a binary sum of (1+t)^e, via repeated Frobenius."""
    terms = set()
    for e in exponents:
        terms.symmetric_difference_update([e])
    assert terms
    order = 0
    while len(terms) > 1:
        step = 1 << (max(terms).bit_length()-1)
        lower = {v for v in terms if v < step}
        upper = {v-step for v in terms if v >= step}
        if lower == upper:
            order += step
            terms = upper
        else:
            terms = lower ^ upper
    return order


def determinant_check(shifts):
    """Compute both actual determinants by permutation expansion at ample precision."""
    moved = translate(shifts)
    q = 1 << (2*mass_bound(len(moved))).bit_length()
    difference = 2*q*sum(map(lowbit, moved))
    base = 2*q*sum(lowbit(x-y) for j, x in enumerate(moved) for y in moved[:j])
    bits = (base+difference).bit_length()
    modulus = 1 << (bits+2)

    @lru_cache(None)
    def log_unit(t):
        value = signed(unit(t, modulus)[0], modulus)
        exponent = 0
        for j in range(bits):
            if value & (4 << j):
                exponent += 1 << j
                value = value*pow(5, -(1 << j), modulus) % modulus
        assert value == 1
        return exponent

    def evaluate(extra):
        size = len(moved)+extra
        matrix = [[log_unit(i+q*j) for i in moved]+[0]*extra for j in range(size)]
        return order_of_sum(sum(row[col] for row, col in zip(matrix, perm)) % (modulus//4)
                            for perm in permutations(range(size)))

    assert evaluate(0) == base
    assert evaluate(1) == base+difference
    log_unit.cache_clear()


def limits():
    rng = Random(3301)
    cases = 0
    for count in range(1, 6):
        for _ in range(10):
            determinant_check(rng.sample(range(-60, 61), count))
            cases += 1
        for gap in (13, 36, 87):
            determinant_check([7+(i << gap) for i in range(count)])
            cases += 1
    print("Determinant pairs", cases)
    h = R+3
    a = (h-1)//2
    log_block = h-a-3
    shifts = log_block-2-26
    assert 2**26 < shifts < 2**27
    assert shifts == 83_048_168 and a == 83_048_197
    # Compare (w+2)*2^(w+a) with 2^(h-3) and 2^(2a) using small integers.
    w = 83_048_169
    assert (w+2).bit_length()+w+a <= min(h-3, 2*a)
    print("Trade shifts, log2 of excluded binary shift budget", shifts, w)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    labels = {}
    totals = [filter_control(h, labels) for h in range(6, 11)]
    print("Sphere labels and points", *(sum(v) for v in zip(*totals)))
    grid_trade(labels)
    assert pixels(list(labels)) == labels
    print("Verified viewer labels", len(labels))
    limits()
    screening()
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
