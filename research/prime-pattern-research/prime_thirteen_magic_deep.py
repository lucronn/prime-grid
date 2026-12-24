"""Screen the 100-million-digit boards through 100 million, sharing one sieve."""

from math import isqrt, prod
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from prime_thirteen_magic_lift import (
    BASE, CELLS, CUT, DIGITS, EXPONENT, FIRST, GRID, ROWS, STEP, build,
    divisor, multiplier, primes_through, product_tree, residues,
)


LIMIT = 100_000_000
COUNT = 1_000_000
BLOCK = 10**16
OLD_U = 1_748_629
OLD_X = 8_471_891
SITES = sorted(n for n in set(GRID + CELLS) if divisor(n) is None)
LINE = {FIRST + i*STEP for i in ROWS}


def batches(start):
    """Sieve independent inclusive segments above the control primes."""
    small = primes_through(isqrt(LIMIT))
    for low in range(start, LIMIT+1, 1_000_000):
        high = min(low+1_000_000, LIMIT+1)
        flags = np.ones(high-low, dtype=bool)
        for p in small:
            flags[-low % p::p] = False
        yield np.flatnonzero(flags) + low


def columns(primes, values):
    """One product tree per segment, reduced down to sets of 32 prime moduli."""
    groups = [primes[i:i+32] for i in range(0, len(primes), 32)]
    levels = [[g.mpz(prod(group)) for group in groups]]
    while len(levels[-1]) > 1:
        prev = levels[-1]
        levels.append([prod(prev[i:i+2]) for i in range(0, len(prev), 2)])
    for value in values:
        reduced = [value]
        for level in reversed(levels[:-1]):
            reduced = [reduced[i//2] % d for i, d in enumerate(level)]
        yield np.fromiter((int(a % p) for a, group in zip(reduced, groups, strict=True)
                           for p in group), dtype=np.int64, count=len(primes))


def powers(primes):
    result = np.ones_like(primes)
    for bit in bin(EXPONENT)[2:]:
        result = result*result % primes
        if bit == "1":
            result = result*BASE % primes
    return result


def invert(values, primes):
    return np.fromiter((pow(int(x), -1, p) for x, p in zip(values, primes, strict=True)),
                       dtype=np.int64, count=len(primes))


def twins(modulus, slope, inverse):
    q = int(g.next_prime(LIMIT))
    assert divisor(q) is None and all(divisor(p) for p in range(LIMIT+1, q))
    f = pow(BASE, EXPONENT, q)
    stride = int(modulus*BLOCK % q)
    u = int(-slope*pow(stride, -1, q) % q)
    start = int((1 + f*(6*modulus - inverse)) % q)
    step = f*stride % q
    v = [(target-start)*pow(step, -1, q) % q for target in (1, 0)]
    assert (slope + u*BLOCK*modulus) % q == 0
    upper = 2*max(GRID + CELLS) + 1 + BLOCK*u*max(GRID + CELLS) + 6 + BLOCK*q*COUNT
    assert 3*upper*BLOCK < multiplier(modulus) - 1
    print("Next prime, slope adjustment, intercept, step, offsets", q, u, start, step, v)
    return q, u, v


def search(last, modulus, slope, inverse, q, u, v):
    """Mark the unique forbidden offset per prime and site in each interval."""
    started = process_time()
    open_shifts = np.ones((3, COUNT), dtype=bool)
    hits = {"linked": [], "twin-a": []}
    seen = 0
    for index, primes in enumerate(batches(last+1)):
        seen += len(primes)
        # N = 1 (mod BASE). All other primes here are coprime to FM and Bq.
        p = primes[primes != BASE]
        raw = p.tolist()
        a, r, m = columns(raw, (slope, inverse, modulus))
        f = powers(p)
        reciprocal = invert(f*m % p, raw)
        intercept = (f*r % p - 1)*reciprocal % p
        gradient = (f*a % p)*reciprocal % p
        block = BLOCK % p
        inv_delta = invert(block*q % p, raw)
        twin_gradient = (gradient + block*u) % p
        twin_start = (intercept - 6 - block*v[0]) % p
        difference = (block*(v[0]-v[1]) % p)*inv_delta % p
        old_gradient = (gradient + block*OLD_U) % p
        old_start = (intercept - 6 - block*OLD_X) % p
        for n in SITES:
            k = (intercept - gradient*n) % p
            open_shifts[0, k[(k > 0) & (k <= COUNT)]-1] = False
            for prime in p[k == 6]:
                hits["linked"].append((int(prime), n))
            for prime in p[(old_start - old_gradient*n) % p == 0]:
                hits["twin-a"].append((int(prime), n))
            first = ((twin_start - twin_gradient*n) % p)*inv_delta % p
            second = (first + difference) % p
            open_shifts[1, first[first < COUNT]] = False
            open_shifts[2, second[second < COUNT]] = False
        if index % 20 == 0 or primes[-1] > LIMIT-1000:
            print("Screened through", primes[-1], "remaining", open_shifts.sum(axis=1),
                  "CPU", round(process_time()-started, 2))
    assert seen == 5_761_455 - 78_498 - 41
    for name, strikes in hits.items():
        strikes.sort()
        assert all(p > 2*CUT for p, _ in strikes)
        remaining = set(SITES) - {n for _, n in strikes}
        print(name, strikes)
        print("Pass union, grid, line, square", len(remaining), len(remaining.intersection(GRID)),
              len(remaining & LINE), len(remaining.intersection(CELLS)))
    selected = []
    for start, row in zip((1, 0, 0), open_shifts, strict=True):
        passing = np.flatnonzero(row) + start
        assert len(passing)
        selected.append(int(passing[0]))
        print("Passing shifts", passing.tolist())
    k, ja, jb = selected
    x = [v[0]+q*ja, v[1]+q*jb]
    print("First k and twin translations", k, x)
    return hits, k, x


def verify(hits, k, x, q, u):
    """Check the selected boards directly, without solving for a forbidden index."""
    last = 1_000_537
    modulus = 10**8*g.primorial(last)
    inverse = pow(g.mpz(BASE), -EXPONENT, modulus)
    scale = 123310520960715451138458397920634358983097629531797
    assert scale == multiplier(modulus)
    boards = {
        "linked": (0, 6),
        "twin-a": (OLD_U, 6 + BLOCK*OLD_X),
        "shift": (0, k),
        "deep-a": (u, 6 + BLOCK*x[0]),
        "deep-b": (u, 6 + BLOCK*x[1]),
    }
    expected = {key: hits.get(key, []) for key in boards}
    results = {key: [] for key in boards}
    # Below the last control the candidates are congruent to the original
    # prime seeds. Check both ends of every digit interval independently.
    assert min(SITES) > last and all(divisor(n) is None for n in SITES)
    assert pow(g.mpz(BASE), EXPONENT, modulus)*inverse % modulus == 1
    with ctx.workprec(384):
        power = arb(BASE)**EXPONENT
        prefix = arb(10)**(DIGITS-24)
        suffix = pow(BASE, EXPONENT, 10**24)
        for n in set(GRID + CELLS):
            for name, (adjust, shift) in boards.items():
                arg = ((scale + BLOCK*adjust)*n + shift)*modulus + (n-1)*inverse
                value = (1 + power*arb(fmpz(int(arg)))) / prefix
                assert n*BLOCK < value < n*BLOCK + 1
                if name.startswith("deep-"):
                    assert (1 + pow(BASE, EXPONENT, q)*arg) % q == int(name == "deep-a")
                    base_arg = (scale*n + 6)*modulus + (n-1)*inverse
                    assert suffix*(arg - base_arg) % 10**24 == 0

    # Directly evaluate 1 + F[(s n + B u n + k) M + (n-1)r] at each
    # prime, including BASE. Use scalar powers and the original remainder
    # routine. Matching the primorial validates the complete set of moduli.
    products = []
    seen = 0
    for i, p in enumerate(batches(last+1)):
        raw = p.tolist()
        seen += len(raw)
        products.append(product_tree([prod(raw[j:j+64]) for j in range(0, len(raw), 64)]))
        pairs = (pair for j in range(0, len(raw), 4096)
                 for _, pair in residues(raw[j:j+4096], (modulus, inverse)))
        m, r = np.array(list(pairs), dtype=np.int64).T
        f = np.array([pow(BASE, EXPONENT, prime) for prime in raw], dtype=np.int64)
        s = np.array([scale % prime for prime in raw], dtype=np.int64)
        for name, (adjust, shift) in boards.items():
            # Reduce before every multiplication, keeping all values below 2^63.
            a = ((s + (BLOCK % p)*adjust) % p*m + r) % p
            high, low = divmod(shift, BLOCK)
            offset = ((high % p)*(BLOCK % p) + low) % p
            b = (offset*m - r) % p
            for n in SITES:
                struck = (1 + f*((a*n+b) % p)) % p == 0
                results[name].extend((int(prime), n) for prime in p[struck])
        if i % 25 == 0:
            print("Direct verification through", p[-1])
    assert seen == 5_761_455 - 78_498 - 41
    assert product_tree(products)*g.primorial(last) == g.primorial(LIMIT)
    for name, strikes in results.items():
        assert sorted(strikes) == expected[name], (name, sorted(strikes))
    print("Verified primes above controls, sites, boards, strikes", seen, len(SITES),
          len(boards), {name: len(values) for name, values in results.items()})


def main():
    assert len(SITES) == 41 and LINE.issubset(SITES)
    controls = primes_through(CUT+1000)[78_498:78_498+41]
    assert controls[-1] == 1_000_537
    wheel = g.primorial(CUT)*10**8
    modulus = wheel*prod(controls)
    slope, inverse = build(wheel, controls)
    q, u, v = twins(modulus, slope, inverse)
    hits, k, x = search(controls[-1], modulus, slope, inverse, q, u, v)
    verify(hits, k, x, q, u)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
