"""Exact real-unit controls and a small-trace supply bound across the fixed TF28 block."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from binomial_bounds import UPPER
from character import jacobi
from cubic_lift import pool
from dyadic import N_BITS
from eta import SUPPLY
from root_descent import auxiliaries
from root_real_price import BIAS
from signed_root import factors
from structure import primes_through


def fundamental(disc):
    """First positive Pell solution from the periodic integer continued fraction."""
    base = isqrt(disc)
    p, denom, digit = 0, 1, base
    left, x, right, y = 1, digit, 0, 1
    steps = 1
    while True:
        p = digit*denom-p
        denom, remainder = divmod(disc-p*p, denom)
        assert not remainder and denom > 0
        # The convergent's signed norm is (-1)^steps times this next denominator.
        if denom == 1 and steps % 2 == 0:
            assert x*x-disc*y*y == 1
            return x, y, steps
        digit = (base+p)//denom
        left, x, right, y = x, digit*x+left, y, digit*y+right
        steps += 1


def pell():
    counts = Counter()
    for n in pool():
        if factors(n) != [(n, 1)]:
            continue
        for q in auxiliaries()[:7]:
            if n == q:
                continue
            disc = q*n
            x, y, steps = fundamental(disc)
            sign = 1 if x % n == 1 else -1
            u, remainder = divmod(x-sign, 2*n)
            t = isqrt(u)
            assert not remainder and t*t == u and y % (2*t) == 0
            z = y//(2*t)
            assert q*z*z == n*t*t+sign and 2*q*t*z == q*y
            assert (sign == 1 and t % 2 == 1) or (sign == -1 and t % 4 == 0)
            counts["fields"] += 1
            counts["positive sign"] += sign == 1
            counts["steps"] += steps
            counts["t at most 64"] += t <= 64
            for v in range(1, 65):
                for eps in (1, -1):
                    b, residue = divmod(n*v*v+eps, q)
                    w = isqrt(b)
                    counts["short equations"] += 1
                    if residue or w*w != b:
                        continue
                    a, c = 2*n*v*v+eps, 2*v*w
                    assert a*a-disc*c*c == 1 and a >= x
                    counts["short solutions"] += 1
                    counts["fundamental hits"] += a == x
    assert counts["fundamental hits"] == counts["t at most 64"]
    print("fundamental Pell", dict(counts))


def spacing():
    counts = Counter()
    for q in (7, 23, 31, 47):
        for v in range(1, 17):
            b = 16*v
            a = q*b
            n = q*b*b-1
            disc = q*n
            for c in range(1, 2*b+1):
                for x in (a*c-2, a*c-1, a*c, a*c+1, a*c+2):
                    w = x*x-disc*c*c
                    if w > 0 and q*c*c > w:
                        continue
                    if w < 0 and disc*q*c*c > a*a*(-w):
                        continue
                    delta = abs(x-a*c)
                    assert a*c*delta <= 3*abs(w)
                    if not delta:
                        counts["central"] += 1
                        continue
                    divisor = gcd(abs(w), 32)
                    assert (q*c*c+delta*delta) % divisor == 0
                    assert divisor*a*a <= 9*(q+1)*w*w
                    counts["positive" if w > 0 else "negative"] += 1
    n, q = 770047, 47
    disc = q*n
    assert factors(n) == [(n, 1)] and 6016**2 == disc+q
    x, y = 42111, 7
    assert x*x-disc*y*y == -4*5*2**12
    a, c = (x*x+disc*y*y)//2, x*y
    assert (a, c) == (1773377281, 294777) and gcd(a, c) == 1
    assert a*a-disc*c*c == 2**26*25
    assert jacobi(disc, 5) == 1 and x % 5 and y % 5
    print("spacing", dict(counts), "halving obstruction", (n, q, a, c))


def trace_checks():
    counts = Counter()
    for base in (7, 23, 31, 127, 175):
        for d in (-19, -5, 3, 13, 17):
            for t in (1, 2, 3):
                ell = abs(d)
                denom = t*t-d-base
                if not denom:
                    continue
                disc = base*(denom**2+4*t*t*base)
                x = Q(denom**2+8*t*t*base, denom**2)
                y = Q(4*t, denom**2)
                trace = 2*x
                assert x*x-disc*y*y == 1
                counts["trace cancellation"] += trace.denominator < denom**2
                counts["guarded"] += (t*t+base) % ell != 0 and denom % ell != 0
                a, b = 1, 0
                previous, current = Q(2), trace
                for j in range(1, 9):
                    a, b = a*x+disc*b*y, b*x+a*y
                    assert current == 2*a and current.denominator == trace.denominator**j
                    previous, current = current, trace*current-previous
                    counts["powers"] += 1
    print("rational trace", dict(counts))


def full_sieve(slope, intercept):
    # Independently counted with a direct per-field odd-prime sieve.
    reference = [(2944, 33577), (5495, 62760), (10558, 118679),
                 (20490, 225979), (39796, 432515)]
    source = Path(__file__).with_name("root_real_sieve.c")
    with TemporaryDirectory() as directory:
        executable = Path(directory)/"sieve"
        run(["cc", "-Wall", "-Wextra", "-O2", str(source), "-o", str(executable)], check=True)
        lines = check_output([str(executable)], text=True).splitlines()
    assert len(lines) == 11
    for height, line in enumerate(lines, 12):
        bits, positive, negative = map(int, line.split())
        assert bits == height
        if bits <= 16:
            assert (positive, negative) == reference[bits-12]
        bound = UPPER*(SUPPLY*intercept+slope*(positive+negative))
        print("full t bits, positive, negative, upper", bits, positive, negative,
              float(min(1, bound)))


def supply():
    heights = (12, 14, 16, 18, 19, 20, 21)
    size = 1 << max(heights)
    assert (N_BITS+28+2*22+1)//2 < N_BITS-2*22-3
    moduli = primes_through(43)[2:]
    totals = Counter()
    checks = 0
    for q in auxiliaries():
        # The candidate is -1 modulo 256 and 1 modulo 3.
        squares = {q*z*z % 256 for z in range(256)}
        thirds = {q*z*z % 3 for z in range(3)}
        for sign in (1, -1):
            pattern = bytes((sign-t*t) % 256 in squares and (sign+t*t) % 3 in thirds
                            for t in range(768))
            mask = bytearray(pattern*(size//768+1))
            mask[0] = 0
            mask[1] = 0  # The known near-square field, already granted separately.
            excluded = [p for p in moduli if jacobi(sign*q, p) != 1]
            for p in excluded:
                mask[::p] = bytes((len(mask)+p-1)//p)
            if q <= 103:
                for t in range(2, 257):
                    direct = any((q*z*z+t*t-sign) % 256 == 0 for z in range(256))
                    direct &= any((q*z*z-t*t-sign) % 3 == 0 for z in range(3))
                    direct &= all(t % p for p in excluded)
                    assert mask[t] == direct
                    checks += 1
            for bits in heights:
                totals[bits] += mask.count(1, 0, (1 << bits)+1)
    # Cost of all-w requests, plus even-character bias on an intersection.
    rates = [(1-Q(1, 2**(w+1))+BIAS)**32 for w in range(97)]
    slope, best = max(((rates[w]-rates[0])/w, w) for w in range(1, 97))
    print("mask checks, best field count, slope", checks, best, float(slope))
    for bits in heights:
        raw = 96*(3*(1 << (bits-2))-1)
        bound = UPPER*(SUPPLY*rates[0]+slope*totals[bits])
        assert totals[bits] <= raw
        print("t bits, mod8 records, sieved records, modeled upper", bits, raw,
              totals[bits], float(min(1, bound)))
    full_sieve(slope, rates[0])


if __name__ == "__main__":
    pell()
    spacing()
    trace_checks()
    supply()
