"""Parity of full divisor counts on the determinant-58 pool, with modeled false hits."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyhash import interval
from proth_diffusion_fareypool import FIRST, LIMIT, SIZE, U, forms, initial, labels
from proth_diffusion_squarerange import prime_table


ELIGIBLE = 19_616_945
SQUARES = 166_500
SIEVE_HASH = "19c0e5d499f5dd7d483a5a05ce6a322a3b2f9cf7ad0243d24f51b14dfcf3ed01"


def next_root(t, d, p, u, first):
    """Lift a simple root from d to d*p for d a power of p."""
    s = first+6*t
    coefficient = 58*pow(4, u, d*p) % (d*p)
    quotient, rem = divmod(1+coefficient*s*s, d)
    assert rem == 0
    digit = -quotient*pow(12*s*coefficient, -1, p) % p
    lifted = t+d*digit
    assert (1+29*pow(2, 2*u+1, d*p)*(first+6*lifted)**2) % (d*p) == 0
    return lifted


def classify(u, first, size, cutoff):
    """Mark odd small valuations with zero, clean labels with one and squares with two."""
    table = prime_table(cutoff)
    state = bytearray([1])*size
    touched = bytes([0, 2, 2])+bytes(253)
    even_progressions = []
    for p, k, c in forms(cutoff):
        if table[p] != p:
            continue
        for t in labels(p, k, c, u, first):
            d = p
            while t < size:
                # Remove the odd valuation. Restore the nested even-power progression.
                e = d*p
                r = next_root(t, d, p, u, first)
                previous = state[r::e]
                state[t::d] = bytes((size-1-t)//d+1)
                if r >= size:
                    break
                state[r::e] = previous.translate(touched)
                even_progressions.append((r, e, p))
                t = next_root(r, e, p, u, first)
                d = e*p

    roots = {}
    for r, e, p in even_progressions:
        for i in range(r, size, e):
            if state[i]:
                assert state[i] == 2
                roots[i] = roots.get(i, 1)*p
    assert len(roots) == state.count(2)
    return state, roots


def sieve():
    state, roots = classify(U, FIRST, SIZE, LIMIT)
    assert state.count(1) == ELIGIBLE and len(roots) == SQUARES
    assert max(roots.values()) == 980_561
    # Independently check every accepted nontrivial square by positive modular powers.
    for i, r in roots.items():
        assert (1+29*pow(2, 2*U+1, r*r)*(FIRST+6*i)**2) % (r*r) == 0
    print("Odd valuations, eligible, nontrivial squares, largest root",
          state.count(0), state.count(1), len(roots), max(roots.values()))
    print("Three-state SHA-256", sha256(state).hexdigest())
    clean = sha256()
    chunk = 1 << 20
    for i in range(0, SIZE, chunk):
        clean.update(state[i:i+chunk].replace(b"\x02", b"\x00"))
    assert clean.hexdigest() == SIEVE_HASH


def small_sieve():
    """Independent small parts by direct gcd with a power of the primorial."""
    modulus = prod(p for p in range(2, 128) if fmpz(p).is_prime())**64
    checks = squares = 0
    for u in range(3, 13):
        state, roots = classify(u, 1, 4096, 127)
        for i, flag in enumerate(state):
            n = 1+58*((1+6*i) << u)**2
            assert n < 2**64
            small = gcd(n, modulus)
            if small == isqrt(small)**2:
                assert flag == 1+(small > 1) and roots.get(i, 1)**2 == small
                squares += small > 1
            else:
                assert flag == 0
            checks += 1
    print("Direct small-part checks and nontrivial squares", checks, squares)


def progressions(u, first, size):
    """Raw divisor pairs through the full square root for small inputs."""
    yield 0, 1, size
    cap = isqrt(58*((first+6*(size-1)) << u)**2)
    for d, k, c in forms(cap):
        low = initial(d, u, first)
        for t in labels(d, k, c, u, first):
            start = low+(t-low) % d
            if start < size:
                yield start, d, (size-1-start)//d+1


def locate(query, size, maps):
    """Probe one half and four quarters, each with a fresh affine permutation."""
    for calls, (a, b) in enumerate(maps, 1):
        low = 0
        high = size//(2 if calls == 1 else 4)
        if not query(a, b, low, high):
            continue
        while high-low > 1:
            middle = (low+high)//2
            calls += 1
            if query(a, b, low, middle):
                high = middle
            else:
                low = middle
        return (low-b)*pow(a, -1, size) % size, calls
    return None, len(maps)


def direct():
    rng = Random(20261217)
    checks = decodes = false = found = 0
    for u, size in ((5, 32), (7, 8), (8, 16), (9, 32)):
        raw = []
        for i in range(size):
            n = 1+58*((1+6*i) << u)**2
            factors = fmpz(n).factor()
            raw.append(prod(e+1 for _, e in factors)//2 % 2)
        sequence = list(progressions(u, 1, size))

        def query(a, b, low, high):
            nonlocal checks
            expected = sum(hit for t, hit in enumerate(raw) if low <= (a*t+b) % size < high)
            actual = interval(sequence, size, a, b, low, high)
            assert actual == expected % 2
            checks += 1
            return actual

        if u == 5:
            assert query(1, 0, 18, 19) and 1+58*(109 << u)**2 == 31**2*734273
        for _ in range(24):
            maps = [(rng.randrange(1, size, 2), rng.randrange(size)) for _ in range(5)]
            t, calls = locate(query, size, maps)
            assert calls <= size.bit_length()+2
            decodes += 1
            if t is not None:
                assert raw[t]
                n = 1+58*((1+6*t) << u)**2
                found += 1
                false += not fmpz(n).is_prime()
    print("Small queries, searches, hits and false hits", checks, decodes, found, false)


def probabilities(h):
    half = Fraction(1, 2) if h % 2 else max(0, Fraction(h, 2)-Fraction(h*(h-1), 4))
    quarter = max(0, Fraction(h, 4)-Fraction(h*(h-1), 16))
    return half, quarter


def controls():
    games = 0
    for size in (8, 16):
        masks = [sum(1 << t for t in range(size) if (a*t+b) % size < size//d)
                 for d in (2, 4) for a in range(1, size, 2) for b in range(size)]
        count = len(masks)//2
        for h in range(1, 5):
            half, quarter = probabilities(h)
            for indices in combinations(range(size), h):
                bits = sum(1 << t for t in indices)
                odds = [(bits & mask).bit_count() % 2 for mask in masks]
                assert sum(odds[:count]) >= half*count
                assert sum(odds[count:]) >= quarter*count
                games += 1
    for j in range(5):
        for x in (0, SIZE//(2 if j == 0 else 4)-1):
            t = 77_123
            maps = [(1, SIZE//2-t)]*j+[(3, (x-3*t) % SIZE)]
            result, calls = locate(lambda a, b, l, r: l <= (a*t+b) % SIZE < r, SIZE, maps)
            assert result == t and calls == j+1+(25 if j == 0 else 24)
    print("Exhaustive small supports and target-size supplied boundaries", games, 10)


def tail(b):
    return Fraction(4, (1 << b)-1)*(Fraction(1, b)+Fraction(1, b+1))


def model():
    r = 1-Fraction(1, 2)*Fraction(5, 8)**4
    for h in range(6):
        half, quarter = probabilities(h)
        assert 1-(1-half)*(1-quarter)**4 >= r*h*(5-h)/6
    floor = min(r*(4*m-Fraction(11, 10)*m*m)/6 for m in (Fraction(3, 2), Fraction(11, 5)))
    assert floor == r*Fraction(869, 1500)
    p = Fraction(1125, 10**10)
    L = tail(17)
    false = SQUARES*p+(ELIGIBLE+SQUARES)*(L*L/2+L/LIMIT**2+p*L+tail(64))
    margin = floor-false-Fraction(1, 2)
    assert margin > Fraction(16274, 10**6)
    print("True-hit floor, false allowance, final lower and margin",
          *(float(x) for x in (floor, false, floor-false, margin)))
    print("Exact margin", margin)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    model()
    controls()
    small_sieve()
    direct()
    check = process_time()
    sieve()
    print("CPU seconds for small controls and target sieve",
          round(check-start, 4), round(process_time()-check, 4))
