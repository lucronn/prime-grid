"""Test the trace-lift obstruction by changing the partition on scaled grids."""
from csv import DictReader, writer
from functools import reduce
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from sys import argv
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_overlay import LEFT, MIRROR, OUTPUT, RIGHT
from grid_record_pellstrip import mul
from grid_record_pixels import small_primes
from grid_record_strip import (
    A, J, LIMIT, P, S, V, bounds, kernel, load_mask, repeated, seed, sieve, sparse, trace,
)

BITS = 332_192_834
EXTENDED = 1_076_446_807
EXCLUSIONS = Path(__file__).with_suffix(".csv")
LATEST_SHA = "12995c286c0c2dc4d46018951b1ece22a60405a6ff95aa01ac215f7eede40b6a"
ONE = (1, 0)


def norm(x):
    return x[0]*x[0]-2*x[1]*x[1]


def difference(x, y):
    return x[0]-y[0], x[1]-y[1]


def quotient(x, y):
    """Exact division in Z[sqrt(2)]."""
    den = norm(y)
    a, b = mul(x, (y[0], -y[1]))
    assert a % den == b % den == 0
    return a//den, b//den


def remainder(x, y):
    den = norm(y)
    a, b = mul(x, (y[0], -y[1]))
    nearest = ((2*a+den)//(2*den), (2*b+den)//(2*den))
    return difference(x, mul(y, nearest))


def lift(group, moduli, numbers, raw, denominator):
    """CRT over oriented ideals, even if two integer norms share a factor."""
    modulus = reduce(mul, (moduli[v] for v in group), ONE)
    value = (0, 0)
    for v in group:
        basis = quotient(modulus, moduli[v])
        # alpha_w = R(w-v) mod alpha_v on this strip.
        scalar = prod(moduli[w][0]-moduli[v][0] for w in group if w != v)
        multiplier = raw[v]*denominator*pow(scalar, -1, numbers[v]) % numbers[v]
        value = value[0]+basis[0]*multiplier, value[1]+basis[1]*multiplier
    top = remainder(value, modulus)
    for v in group:
        residual = difference(top, (denominator*raw[v], 0))
        quotient(residual, moduli[v])
    return top, (denominator, 0)


def bits(piece):
    # An integer upper bound on the projective height in bits.
    return max(abs(a)+2*abs(b) for a, b in piece).bit_length()


def advance(piece):
    top, bottom = piece
    for _ in range(3):
        bottom = mul(bottom, bottom)
        top = difference(mul(top, top), mul((2, 0), bottom))
    return top, bottom


def check_edge(before, after, numbers):
    exact = inexact = 0
    for group, source in before:
        top, bottom = advance(source)
        for target_group, target in after:
            shared = group & target_group
            if not shared:
                continue
            delta = difference(mul(top, target[1]), mul(bottom, target[0]))
            modulus = prod(numbers[v] for v in shared)
            size = abs(norm(delta))
            assert size % modulus == 0
            assert size < 1 << (2*(8*bits(source)+bits(target)+6))
            if size:
                inexact += len(shared)
            else:
                exact += len(shared)
    assert exact+inexact == len(numbers)
    return exact, inexact


def checkpoint(x, n):
    if gcd((x-2)*(x+1), n) > 1:
        return "composite"
    if (x+2)*(x-1) % n == 0:
        return "prime"
    return "open"


def controls():
    cases = ((15, 29, 9), (19, 37, 51), (23, 43, 119), (27, 49, 279),
             (31, 53, 303), (33, 59, 511))
    total = primes = removed = screened = after = 0
    for p, s, a in cases:
        radius, j = bounds(a, p, s)
        trial = lcm(*range(1, 2*radius+1))
        base = (a*((1 << p)-1))**2 << s
        for v in range(-radius, radius+1):
            n = base-(1+(v << j))**2
            u = int(seed(fmpz(n)))
            value = repeated(u, s-1, n)
            result = checkpoint(value, n)
            prime = bool(fmpz(n).is_prime())
            assert result == "open" or (result == "prime") == prime
            total += 1
            primes += prime
            removed += result == "composite"
            if gcd(n, trial) == 1:
                screened += 1
                after += result == "composite"
    assert (total, primes, removed, screened, after) == (3598, 133, 1625, 1125, 5)
    # A deliberately chosen qualifying short-order trace at a scaled prime.
    p, s, v = 59, 117, -442_351
    n = ((A*((1 << p)-1))**2 << s)-(1+(v << (p+(s-1)//2)))**2
    assert fmpz(n).is_prime()
    u = trace(3, (n+1) >> s, n)
    assert fmpz(u-2).jacobi(n) == 1 and fmpz(u+2).jacobi(n) == -1
    assert checkpoint(repeated(u, s-1, n), n) == "prime"
    print("labels, primes, early rejects, screened, screened early rejects",
          total, primes, removed, screened, after)


def scaled_sample():
    """Keep the real midpoint and strip length while scaling only p and s."""
    p, s = 59, 117
    with TemporaryDirectory() as folder:
        flags = sieve(kernel(folder), A, p, s, [1 << 20])
    indices = np.flatnonzero(flags)
    assert len(indices) == 7_469_990
    base = (A*((1 << p)-1))**2 << s
    primes = 0
    step = (len(indices)-1)//4096
    for v in map(int, indices[::step][:4096]-V):
        n = base-(1+(v << (p+(s-1)//2)))**2
        u = int(seed(fmpz(n)))
        assert checkpoint(repeated(u, s-1, n), n) == "open"
        primes += int(fmpz(n).is_prime())
    assert primes == 545
    print("4096 cases through 2^20, primes, early decisions", primes, 0)


def adaptive():
    # The first group deliberately joins two inputs sharing the prime 223.
    p, s, a = 19, 37, 51
    radius, j = bounds(a, p, s)
    trial = lcm(*range(1, 2*radius+1))
    y = a*((1 << p)-1) << ((s-1)//2)
    moduli = {v: (1+(v << j), -y) for v in range(-radius, radius+1)}
    numbers = {v: -norm(alpha) for v, alpha in moduli.items() if gcd(norm(alpha), trial) == 1}
    shared = [(v, w, gcd(numbers[v], numbers[w])) for v, w in combinations(numbers, 2)
              if gcd(numbers[v], numbers[w]) > 1]
    assert shared == [(-46, 44, 223)]
    raw = {v: int(seed(fmpz(n))) for v, n in numbers.items()}
    history = []
    exact = inexact = 0
    for i in range(s+2*p-1):
        buckets = {}
        for v in numbers:
            # Rotate between seed groups, one group, and a changing partition.
            group = raw[v] if i < 4 else ((v+i)**2 + i*v) % (1+i%6)
            buckets.setdefault(group, set()).add(v)
        if i == 4:
            buckets = {0: set(numbers)}
        current = [(group, lift(group, moduli, numbers, raw, 3 if i % 2 else 1))
                   for group in buckets.values()]
        if i >= 3:
            hits, misses = check_edge(history[i-3], current, numbers)
            exact += hits
            inexact += misses
        history.append(current)
        raw = {v: (x*x-2) % numbers[v] for v, x in raw.items()}
    assert exact and inexact
    print("labels, stages, exact and nonexact three-step transitions", len(numbers),
          len(history), exact, inexact)


def current_mask():
    """Apply the additional exclusions to the archived full-strip mask."""
    flags = load_mask()
    with EXCLUSIONS.open() as stream:
        for row in DictReader(stream):
            flags[V+int(row["shift"])] = 0
    if sha256(np.packbits(flags, bitorder="little")).hexdigest() != LATEST_SHA:
        raise ValueError("Unexpected extended strip mask")
    return flags


def more_factors(flags):
    """Scan from the original cutoff through the first newly rejected mirror pair."""
    first = LIMIT+1
    primes = bytearray([1])*(EXTENDED-LIMIT)
    for q in small_primes(isqrt(EXTENDED)):
        start = -first % q
        primes[start::q] = bytes((len(primes)-1-start)//q+1)
    assert primes.count(1) == 133_056
    hits = {}
    for index in np.flatnonzero(np.frombuffer(primes, np.uint8)):
        q = first+int(index)
        if q%8 not in (1, 7):
            continue
        center = -pow(2, -J, q)
        offset = A*(1-pow(2, -P, q))*int(fmpz(2).sqrtmod(q)) % q
        for root in (center+offset, center-offset):
            v = (root+q//2) % q-q//2
            if abs(v) <= V and flags[V+v]:
                assert fmpz(q).is_prime() and sparse(A, P, S, v, q) == 0
                hits.setdefault(v, q)
    assert len(hits) == 640 and len(set(hits.values())) == 637
    with OUTPUT.open() as stream:
        matches = {int(row[name]) for row in DictReader(stream) for name in ("v", "w")}
    assert len(matches) == 4988 and hits.keys() & matches == {-18_051_762}
    assert hits[-18_051_762] == EXTENDED
    if "--export" in argv:
        with EXCLUSIONS.open("w", newline="") as stream:
            table = writer(stream)
            table.writerow(["shift", "first_new_factor", "in_mirror_matches"])
            table.writerows((v, q, int(v in matches)) for v, q in sorted(hits.items()))
    expected = flags.copy()
    expected[V+np.array(list(hits))] = 0
    assert np.array_equal(current_mask(), expected)
    print("newly excluded, remaining", len(hits), np.count_nonzero(flags)-len(hits))


def anchor(flags):
    q, v = EXTENDED, -18_051_762
    assert flags[V+v] and flags[V+MIRROR-v]
    with OUTPUT.open() as stream:
        row, = (row for row in DictReader(stream) if int(row["v"]) == v)
    assert int(row["w"]) == MIRROR-v == 17_299_394
    for shift in (v, MIRROR-v):
        for pixel in (LEFT, RIGHT):
            assert fmpz(pixel+2*shift).is_prime()
    assert LIMIT < q and fmpz(q).is_prime()
    assert sparse(A, P, S, v, q) == 0
    assert (pow(2, S, q)*(A*(pow(2, P, q)-1))**2-(1+v*pow(2, J, q))**2) % q == 0
    assert sparse(A, P, S, v, q*q) != 0
    two_part = (q*q-1) & -(q*q-1)
    assert two_part == 16
    for d in range(1, 46, 2):
        assert trace(d*d+2, 3*two_part, q) != 2
    print("shift, factor, V48(3) mod factor", v, q, trace(3, 48, q))


def record():
    flags = load_mask()
    n = int(np.count_nonzero(flags))
    assert n == 4_982_329 and LIMIT > 2*V
    assert 2*J+24 == BITS and 2*A*A-V*V-1 > 1 << 24
    # 45 stages, cheapest subsequence has 15 entries and spans 42 squarings.
    assert 3156**2 < 2*n < 3157**2
    assert 3157*BITS < 3*(1 << 40)
    assert 45**2*n < 2*71_026**2
    assert 2*n*110_000**2 > (45*n)**2
    assert 3*((1 << 51)-1) > 4*n*BITS
    stages = S+2*P-1
    assert 104*stages*1_000_000 < 104_000_016*(stages-50)
    annual_bits = 8*320_000_000_000*31_557_600
    assert 104*annual_bits//((stages-50)*BITS) == 76_137
    assert 4_309_374*(stages-50)*BITS > 56*104*annual_bits
    assert (S+2*P-1)//45 == 7_382_062
    print("adaptive compression ceiling", 45*(n/2)**0.5)
    print("active labels forced out of a 110000-fold window",
          n-(45*n)**2//(2*110_000**2))
    more_factors(flags)
    anchor(flags)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    start = process_time()
    controls()
    adaptive()
    record()
    if "--scaled" in argv:
        scaled_sample()
    print("CPU s", round(process_time()-start, 3))
