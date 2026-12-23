"""Exact orders, the odd-square recurrence, and short Jacobi screening controls."""

from collections import Counter
from functools import reduce
from operator import xor

from binary_rank import timed
from conic_divisor import valuation
from inert_cube import inert_pool
from mass_parity import predicted, sign_classes
from primitive import divisors, multiply
from signed_root import factors, run_controls
from structure import primes_through


def translate(exponent):
    word = 1
    while exponent:
        step = exponent & -exponent
        word ^= word << step
        exponent -= step
    return word


def orders():
    length = 4096
    traces = [0, 2]
    for _ in range(2, length):
        traces.append((traces[-1] << 1) ^ traces[-2])
    shift = [translate(j) for j in range(2*length)]
    sparse = Counter()
    first = {}
    for n in range(1, length, 2):
        ds = divisors(n)
        expected = predicted(factors(n))
        trace = reduce(xor, (traces[d] for d in ds))
        raw = reduce(xor, (shift[n-d] ^ shift[n+d] for d in ds))
        assert valuation(trace) == 1+2*expected
        assert valuation(raw) == 2+4*expected
        for j in range(2, 13):
            half = 1 << j
            actual = (trace >> (half-1)) & 1
            by_class = sum(d % (2*half) in (half-1, half+1) for d in ds) % 2
            assert actual == by_class
            sparse["checks"] += 1
            if (n+1) % (2*half) == 0:
                assert not actual
                sparse["forced zero"] += 1
            if valuation(n+1) == j and not actual:
                first.setdefault(j, n)
    print("order pairs", length//2, "sparse moments", dict(sparse), "unprotected boundary", first)


def product_mod(left, right, mask):
    return multiply(left, right) & mask


def odd_square_series(limit):
    return sum(1 << (j*j) for j in range(1, limit+1, 2) if j*j <= limit)


def duplication(limit, depth):
    mask = (1 << (limit+1))-1
    delta = odd_square_series(limit)
    inverse = [1]
    moments = {}
    for h in range(depth):
        square = product_mod(inverse[h], inverse[h], mask)
        term = product_mod(delta, square, mask)
        value = 0
        while term:
            value ^= term
            term = product_mod(term, term, mask)
        moments[2*h+1] = value
        inverse.append(reduce(xor, (product_mod(moments[2*j+1], inverse[h-j], mask)
                                    for j in range(h+1))))
    return moments


def trace_bit(d, r):
    # [u^r] C_d(u) via the geometric kernel u*q/(1+u*q+q²).
    return d >= r and not (((d-r)//2) & (r-1))


def lambert(limit, r):
    # Each divisor d with a nonzero trace coefficient contributes at every multiple.
    word = 0
    for d in range(r, limit+1, 2):
        if trace_bit(d, r):
            for n in range(d, limit+1, d):
                word ^= 1 << n
    return word


def jacobi(limit, depth):
    # Expand J(u)/J(0) over F₂ via the factors 1+u q^m/(1+q^{2m}).
    mask = (1 << (limit+1))-1
    rows = [1]+[0]*depth
    for m in range(1, limit+1):
        for degree in range(min(depth, m), 0, -1):
            if m+degree*(degree-1)//2 > limit:
                continue
            term = rows[degree-1] << m
            while term & mask:
                rows[degree] ^= term & mask
                term <<= 2*m
    quotient = [0]
    for r in range(1, depth+1):
        numerator = rows[r] if r % 2 else 0
        quotient.append(numerator ^ reduce(xor, (product_mod(rows[j], quotient[r-j], mask)
                                                 for j in range(1, r)), 0))
    return quotient


def identities():
    limit = 2047
    moments = duplication(limit, 16)
    direct = jacobi(limit, 31)
    for r, row in moments.items():
        assert row == lambert(limit, r) == direct[r], r
    delta = odd_square_series(limit)
    mask = (1 << (limit+1))-1
    powers = [1]
    for _ in range(31):
        powers.append(product_mod(powers[-1], delta, mask))
    checks = Counter()
    for n in range(7, limit+1, 8):
        def bit(r):
            return (moments[r] >> n) & 1

        assert bit(1) == bit(3) == 0
        assert bit(5) == (powers[7] >> n) & 1
        residue = 3 if n % 16 == 15 else 1
        assert bit(5) == sum(d % 8 == residue for d in divisors(n)) % 2
        checks["7 mod 8"] += 1
        if n % 16 == 15:
            assert not bit(7)
            checks["15 mod 16"] += 1
        if n % 32 == 31:
            assert bit(5) == bit(11)
            assert bit(9) == ((powers[7] ^ powers[15] ^ powers[23]) >> n) & 1
            checks["31 mod 32"] += 1
    for d in range(1, 32, 2):
        partner = -pow(d, -1, 32) % 32
        assert trace_bit(d, 7) == trace_bit(partner, 7)
        assert (trace_bit(d, 5) ^ trace_bit(d, 11)) == (trace_bit(partner, 5) ^ trace_bit(partner, 11))
    print("Jacobi, Lambert and duplication", len(moments)*(limit+1), dict(checks))


def controls():
    times = Counter()
    with timed(times, "pool"):
        cases = inert_pool()
    with timed(times, "extra"):
        trial = primes_through(997)
    run_controls(cases, "uniform", lambda n, c: True, times["pool"])
    run_controls(cases, "TF997", lambda n, c: all(p == n or n % p for p in trial),
                 times["pool"]+times["extra"])
    for cap in (1, 3, 5, 9, 13):
        def keep(n, counts):
            ds = divisors(n)
            counts["divisors"] += len(ds)
            for r in range(1, cap+1, 2):
                if sum(trace_bit(d, r) for d in ds) % 2:
                    return False
            return True

        run_controls(cases, f"through u^{cap}", keep, times["pool"])
    run_controls(cases, "classes", lambda n, c: not sign_classes(divisors(n), 7), times["pool"])


if __name__ == "__main__":
    orders()
    identities()
    controls()

