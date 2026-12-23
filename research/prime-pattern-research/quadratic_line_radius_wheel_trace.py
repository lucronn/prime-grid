"""Prescribe a Jacobi sign on every nonzero lift in a radius trace."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from primitive import divide, multiply
from quadratic_line_middle import divisors
from quadratic_line_radius import X_BITS
from quadratic_line_radius_box_phase import multipoint, rational_tree
from quadratic_line_radius_boxes import in_box
from quadratic_line_radius_code import Decoder
from quadratic_line_radius_cubic_tree import CubicField
from quadratic_line_radius_newton import FULL, TRIM, POWER
from quadratic_line_radius_orientation import selected
from quadratic_line_radius_ternary import first_power
from structure import primes_through


def split_primes(limit):
    return [p for p in primes_through(limit) if p % 8 in (1, 7)]


def offsets(negative, positive):
    return np.array([i for i in range(-negative, positive+1) if i], dtype=np.int64)


def sign_vector(p, a, exponent, positions):
    """A missing vector means at least one lift is singular at p."""
    lead = (pow(2, a, p)-1)**2 % p
    step = 8*pow(3, exponent, p) % p
    if not lead:
        return None
    root = -lead*pow(step, -1, p) % p
    if root <= positions[-1] or root-p >= positions[0]:
        return None
    if len(positions) < 100:
        return sum((pow(int(lead+step*k), (p-1)//2, p) == p-1) << i
                   for i, k in enumerate(positions))
    nonresidue = np.ones(p, dtype=np.uint8)
    half = np.arange(1, (p+1)//2, dtype=np.int64)
    nonresidue[half**2 % p] = 0
    bits = nonresidue[(lead+positions*step) % p]
    return int.from_bytes(np.packbits(bits, bitorder="little"), "little")


def reduce_column(bits, choice, basis):
    while bits:
        j = bits.bit_length()-1
        if j not in basis:
            break
        col, used = basis[j]
        bits ^= col
        choice ^= used
    return bits, choice


def verify_conductor(rule, primes):
    modulus = prod(primes)
    head = (pow(2, X_BITS, modulus)-1)**2 % modulus
    step = 8*pow(3, POWER-1-rule.drop, modulus) % modulus
    for k in range(-rule.negative, rule.positive+1):
        assert fmpz((head+step*k) % modulus).jacobi(modulus) == (1 if k == 0 else -1)
    # Independent Euler products at both ends, at the nearest aliases and at zero.
    for k in (-rule.negative, -1, 0, 1, rule.positive):
        parity = 0
        for p in primes:
            numerator = (pow(2, X_BITS, p)-1)**2+8*k*pow(3, POWER-1-rule.drop, p)
            symbol = pow(numerator, (p-1)//2, p)
            assert symbol in (1, p-1)
            parity ^= symbol == p-1
        assert parity == (k != 0)
    degree = 1+sum(p-1 for p in primes)
    print("Conductor count, largest prime, bit length, denominator degree, fourth root",
          len(primes), max(primes), modulus.bit_length(), degree, round(degree**.25, 4))
    print("Reduced degree and fourth root", reduced_degree(primes),
          round(reduced_degree(primes)**.25, 4))


def reduced_degree(primes):
    at_one = sum(p % 8 == 7 for p in primes) % 2
    return at_one+sum((p-1)//2 for p in primes)


def target(rule, wheel):
    start = process_time()
    positions = offsets(rule.negative, rule.positive)
    width = len(positions)
    ones = (1 << width)-1
    basis = {}
    admissible = []
    seen = {}
    short = ()
    for p in wheel:
        vector = sign_vector(p, X_BITS, POWER-1-rule.drop, positions)
        if vector is None:
            continue
        if rule == FULL and not short:
            if vector == ones:
                short = (p,)
            elif vector ^ ones in seen:
                short = (seen[vector ^ ones], p)
            seen.setdefault(vector, p)
        if len(basis) < width and len(admissible) < width+128:
            column, choice = reduce_column(vector, 1 << len(admissible), basis)
            admissible.append(p)
            if column:
                basis[column.bit_length()-1] = column, choice
        if len(basis) == width and (rule == TRIM or short):
            break
    elapsed = process_time()-start
    residual, solution = reduce_column(ones, 0, basis)
    print("Drop, aliases, admissible columns used, rank, construction CPU",
          rule.drop, width, len(admissible), len(basis), round(elapsed, 5))
    assert not residual and len(basis) == width
    chosen = [p for i, p in enumerate(admissible) if solution >> i & 1]
    verify_conductor(rule, chosen)
    if rule == FULL:
        print("First complementary solution", short)
        if short:
            verify_conductor(rule, short)


def toy_conductor(a, step):
    x = 2**a
    pos = offsets(x*x//step, 2*x*x//step)
    if not len(pos):
        return None
    candidates = split_primes(127)
    sets = [*combinations(candidates, 1), *combinations(candidates, 2)]
    for primes in sorted(sets, key=prod):
        modulus = prod(primes)
        if modulus**2 > x-2 or gcd(x-1, modulus) != 1:
            continue
        if all(fmpz((x-1)**2+int(k)*step).jacobi(modulus) == -1 for k in pos):
            return modulus
    return None


def toy_label(n, a, h, modulus, stats):
    step = 8*h
    x = 2**a
    answer = len(divisors(n))//2 % 2
    raw = first_only = signed = linear = equal = third = 0
    for k in range(-((n-1)//step), (2*x*x-1-n)//step+1):
        m = n+k*step
        assert m % 3 == n % 3 != 0
        assert fmpz(m).jacobi(modulus) == (1 if k == 0 else -1)
        local_signed = local_linear = local_equal = local_third = 0
        phase = (1, 2, 3)[8*k % 3]
        for d in divisors(m):
            e = m//d
            if not (in_box(d, e, a) and d % 8 == e % 8 and d % 8 in (1, 7)):
                continue
            chi_d = int(fmpz(d).jacobi(modulus))
            chi_e = int(fmpz(e).jacobi(modulus))
            assert chi_d*chi_e == (1 if k == 0 else -1)
            local_signed += chi_d
            local_third ^= (chi_d < 0) ^ (d % 3 == 2)
            if selected(d):
                local_equal ^= chi_d == chi_e
                local_linear ^= 1 ^ (chi_d < 0) ^ (chi_e < 0)
                raw ^= phase
                first_only ^= phase*(chi_d > 0)
            stats["pairs"] += 1
        assert local_signed % 4 == 2*local_equal == 2*local_linear
        assert local_equal == (answer if k == 0 else 0)
        signed ^= phase*(local_signed % 4//2)
        linear ^= phase*local_linear
        equal ^= phase*local_equal
        third ^= phase*local_third
        stats["nonzero offsets"] += k != 0
    assert answer == signed == linear == equal
    if n % 3 == 2:
        assert answer == third
        stats["oriented labels"] += 1
    else:
        stats["bad third branch"] += answer != third
    stats["raw misses"] += raw != answer
    stats["missing side"] += first_only != answer
    stats["labels"] += 1
    return answer, signed, linear, equal


def miniature():
    stats = Counter()
    decoder = Decoder(17)
    for a in range(9, 30, 2):
        x = 2**a
        h = first_power(x*x)//9
        wheel = toy_conductor(a, 8*h)
        if wheel is None:
            stats["skipped heights"] += 1
            continue
        print("Toy height and conductor", a, wheel)
        for u in (1, 3, 5):
            maximum = min(33, isqrt(x-2)//(wheel*u))
            if not maximum:
                continue
            words = [0]*4
            for j, t in enumerate(range(1, maximum+1, 2)):
                n = (x-1)**2-x*(wheel*u*t)**2
                bits = toy_label(n, a, h, wheel, stats)
                for i, bit in enumerate(bits):
                    words[i] ^= decoder.tags[j]*bit
            assert len(set(words)) == 1
            stats["words"] += 1
    print("Toy checks", dict(stats))
    for key in ("oriented labels", "bad third branch", "raw misses", "missing side"):
        assert stats[key] > 0, key


def polynomial_gcd(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return a


def quotient(poly, factor):
    answer, remainder = divide(poly, factor)
    assert not remainder
    return answer


def endpoint_fractions(primes, start, step, length):
    den = 3  # 1+y
    for p in primes:
        den = multiply(den, (1 << p)-1)
    numerators = []
    for offset in (0, length):
        numerator = 0
        for p in primes:
            bits = sum((pow(start+step*(offset+j), (p-1)//2, p) == p-1) << j
                       for j in range(p))
            numerator ^= multiply(bits, quotient(den, (1 << p)+1))
        numerators.append(numerator)
    common = polynomial_gcd(den, numerators[0])
    assert common == polynomial_gcd(den, numerators[1])
    original = (den, *numerators)
    reduced = tuple(quotient(v, common) for v in original)
    assert reduced[0].bit_length()-1 == reduced_degree(primes)
    return original, reduced


def weight(value, primes):
    return sum(fmpz(value).jacobi(p) < 0 for p in primes) % 2


def weighted_trees():
    stats = Counter()
    prime_sets = [(7,), (17,), (7, 17), (7, 23)]
    for primes, start, step, length in product(prime_sets, (1, 7), (24, 96), (11, 39, 75)):
        polynomials = endpoint_fractions(primes, start, step, length)
        stats["paired gcds"] += 1
        indices = [j for j in range(length) if weight(start+step*j, primes)]
        for order in (27, 81):
            field = CubicField(order)
            # Outer 1+24i, with two babies and three giant blocks.
            points = [field.phase((1+48*b)*step) for b in range(3)]
            for den, left, right in polynomials:
                leaves = []
                for i in range(2):
                    def substitute(poly, shift):
                        return [field.phase(24*i*(step*j+shift)) if poly >> j & 1 else 0
                                for j in range(poly.bit_length())]

                    leaves.append((substitute(den, 0), substitute(left, start),
                                   substitute(right, start+step*length)))
                tree = rational_tree(field, leaves)
                for b, (d, l, r) in enumerate(multipoint(field, tree, points)):
                    lead = 1+48*b
                    scale = field.mul(field.phase(lead*start), field.inverse(d))
                    tail = field.power(points[b], length)
                    value = field.mul(scale, l ^ field.mul(tail, r))
                    direct = 0
                    for i, j in product(range(2), indices):
                        direct ^= field.phase((lead+24*i)*(start+step*j))
                    assert value == direct
                    stats["giant blocks"] += 1
                    stats["wrong endpoints"] += field.mul(scale, l ^ field.mul(tail, l)) != direct
            if length != 11:
                continue
            period = prod(primes)
            for shift in (0, period, 2*period):
                direct = repeated = 0
                for i in range(period):
                    term = 0
                    for j in range(length):
                        term ^= field.phase((start+step*(shift+i))*(1+24*j))
                    direct ^= weight(start+step*(shift+i), primes)*term
                    repeated ^= weight(start+step*i, primes)*term
                assert direct == repeated
                stats["weighted outer blocks"] += 1
    print("Periodic rational trees", dict(stats))
    assert stats["wrong endpoints"]


if __name__ == "__main__":
    ctx.threads = 1
    wheel = split_primes(2**20)
    assert len(wheel) == 41_003
    for rule in (FULL, TRIM):
        target(rule, wheel)
    miniature()
    weighted_trees()
