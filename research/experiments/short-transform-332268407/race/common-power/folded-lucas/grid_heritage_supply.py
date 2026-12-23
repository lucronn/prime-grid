"""Fourth-root certificates and a bounded check of the full-scale quartic grid."""
from argparse import ArgumentParser
from math import ceil, expm1, fsum, log, log1p, prod
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as g
import numpy as np
from flint import arb, ctx, fmpz

from grid_census import checked_ms, YEAR
from grid_strip_holdout import small_primes

S, H = 82_589_933, 458_270
LIMIT = 1 << 27
LAST = 134_217_721
SURVIVORS = 7_189_692


def conditions(s, h, v):
    """The primality of 2^s - 1 is a separate input."""
    b = v.bit_length()
    t = (s + h + b).bit_length()
    return (s % 4 == 1 and v > 0 and v % 2 == 1 and
            h >= b + 2*t + 4 and s > h + b)


def verify(s, h, v, z):
    """Use only the supplied z and the known Mersenne prime."""
    if not conditions(s, h, v):
        return False
    f = v * ((1 << s) - 1) << h
    n = g.mpz(f)**4 + 1
    y = g.powmod(z, 1 << (h-1), n)
    w = g.powmod(y, 1 << s, n)
    a = g.powmod(y, v, n)
    if (g.powmod(w, v, n) + a) % n:
        return False
    test = a * (a+1) % n
    for r, _ in fmpz(v).factor():
        e = v // int(r)
        test = test * (g.powmod(w, e, n) + g.powmod(y, e, n)) % n
    return test != 0


def backup(s, h, v, u):
    """Check order P^2 using a second residue from the same squaring stream."""
    if not conditions(s, h, v):
        return False
    p = (1 << s) - 1
    if (v << h)**4 >= p*p-1:
        return False
    n = 1 + (g.mpz(p) * v << h)**4
    if g.gcd(u, n) != 1:
        return False
    x = g.powmod(u, 1 << s, n)
    return x != u % n and (g.powmod(x, 1 << s, n)*u - x*x) % n == 0


def search_step(s, h, v, base, kernel=None):
    """One binary chain for Euler, with shifted checkpoints to emit both witnesses."""
    f = v * ((1 << s) - 1) << h
    n = g.mpz(f)**4 + 1
    assert conditions(s, h, v) and g.gcd(base, n) == 1
    x = g.powmod(base, v**3, n)
    if kernel is not None:
        assert kernel.n == n
        x = kernel.encode(x)

    def advance(value, length):
        if kernel is None:
            return g.powmod(value, 1 << length, n)
        for _ in range(length):
            value = kernel.square(value)
        return value

    cursor = 0
    a, b = [], []
    for i in range(5):
        if i < 4:
            save = 3*h + i*s
            x = advance(x, save - cursor)
            b.append(x if kernel is None else kernel.decode(x))
            cursor = save
        stop = 4*h - 1 + i*s
        x = advance(x, stop - cursor)
        a.append(x if kernel is None else kernel.decode(x))
        cursor = stop
    assert cursor == 4*(s+h)-1
    left = a[4] * a[0] * a[2]**6 % n
    right = a[1]**4 * a[3]**4 % n
    if (g.powmod(left, v, n) + g.powmod(right, v, n)) % n:
        return None
    top = b[3] * b[1]**3 % n
    bottom = b[0] * b[2]**3 % n
    z = top * g.invert(bottom, n) % n
    ratio = a[2]*a[0]*g.invert(a[1]*a[1], n) % n
    return z, g.powmod(ratio, 2*v, n)


def reduced():
    count = hits = misses = attempts = 0
    for s, h in ((61, 32), (89, 39), (89, 51)):
        p = (1 << s) - 1
        assert fmpz(p).is_prime()
        for v in range(1, 1024, 2):
            if v % 3 == 0:
                continue
            f = v * p << h
            n = g.mpz(f)**4 + 1
            prime = bool(fmpz(int(n)).is_prime())
            count += 1
            hits += prime
            assert all(not verify(s, h, v, bad) for bad in (0, 1, n-1))
            for i in range(1, 129):
                base = 3*i*i
                if g.gcd(base, n) != 1:
                    continue
                attempts += 1
                result = search_step(s, h, v, base)
                assert (result is not None) == (g.powmod(base, (n-1)//2, n) == n-1)
                if result is None:
                    assert not prime
                    break
                z, u = result
                assert z == g.powmod(base, f**3, n)
                assert u == g.powmod(base, (n-1)//(p*p), n)
                if not verify(s, h, v, z):
                    misses += 1
                    continue
                assert prime and g.powmod(z, f, n) == 1
                for r in [2, p] + [int(q) for q, _ in fmpz(v).factor()]:
                    assert g.powmod(z, f//r, n) != 1
                    assert not verify(s, h, v, g.powmod(z, r, n))
                # Independent order proof using P^4 > sqrt(n).
                assert p**8 > n and g.gcd(g.powmod(base, (n-1)//p, n) - 1, n) == 1
                break
            else:
                raise AssertionError("No witness found at a prime")
    assert (count, hits, misses, attempts) == (1023, 21, 5, 1028)
    print("Reduced candidates, primes, order misses, tests", count, hits, misses, attempts)


def integrated():
    """Use the sparse step on every survivor and compare with the direct power."""
    from grid_heritage_norm import Fourth

    s, h = 521, 38
    p = (1 << s) - 1
    assert fmpz(p).is_prime()
    wheel = g.primorial(65_536)
    screened = 0
    decisions = []
    for v in range(1, 4096, 2):
        if v % 3 == 0:
            continue
        n = 1 + (g.mpz(p) * v << h)**4
        if g.gcd(n, wheel) != 1:
            continue
        screened += 1
        result = search_step(s, h, v, 3, Fourth(s, h, v))
        assert (result is not None) == (g.powmod(3, (n-1)//2, n) == n-1)
        if result is None:
            continue
        z, u = result
        assert z == g.powmod(3, (v*p << h)**3, n)
        assert u == g.powmod(3, (n-1)//(p*p), n)
        assert backup(s, h, v, u)
        assert not backup(s, h, v, g.powmod(u, p, n))
        assert p**8 > n and g.gcd(g.powmod(3, (n-1)//p, n) - 1, n) == 1
        decisions.append((v, n.bit_length(), verify(s, h, v, z)))
    print("Integrated survivors, certified primes and short proof result", screened, decisions)
    assert screened == 365 and decisions == [(373, 2271, True), (845, 2275, False), (2509, 2282, True)]


def native_screen():
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as folder:
        program = Path(folder) / "sieve"
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Wpedantic",
             source, "-o", program], check=True)
        output = check_output([program], text=True)
    print(output, end="")
    final = output.splitlines()[-2].split()
    assert final[:3] == [str(LIMIT), "1900565", str(SURVIVORS)]
    assert final[4:] == ["1", str(LAST), "482497654614514", "f7a53326048f14a7"]


def pow_two(exponent, primes):
    values = np.ones(len(primes), dtype=np.int64)
    for digit in bin(exponent)[2:]:
        values = (values * values << int(digit)) % primes
    return values


def scale():
    assert conditions(S, H, (1 << 40) - 1)
    assert 2*(S-1) > S + H + 40
    assert 4*(H+40) < 2*(S-1)
    assert prod([5, 7, 11, 13, 17, 19, 23, 29]) > LIMIT
    digits = arb(2).log()/arb(10).log()
    first = 4*(S + H)
    assert (first-1)*digits > 100_000_000 and first*digits < 100_000_001
    assert (first+108)*digits < 100_000_034

    # Independent odd-prime sieve. Check both endpoints without computing eighth roots.
    small = list(small_primes(65536))
    log_wheel = [fsum(-log1p(-1/p) for p in small)]
    count = sum(1 for p in small if p % 8 == 1)
    for p in small:
        for v in (1, LAST):
            assert (1 + pow(v*(pow(2, S+H, p) - pow(2, H, p)), 4, p)) % p
    inv = [(p, (p+1)//2) for p in small if p > 2 and p*p < LIMIT]
    for start in range(65537, LIMIT, 1 << 20):
        stop = min(start + (1 << 20), LIMIT+1)
        flags = np.ones((stop-start)//2, dtype=bool)
        for p, half in inv:
            flags[-start*half % p::p] = False
        primes = start + 2*np.flatnonzero(flags)
        log_wheel.append(float(-np.log1p(-1.0/primes).sum()))
        q = primes[primes % 8 == 1]
        count += len(q)
        coefficient = (pow_two(S+H, q) - pow_two(H, q)) % q
        for v in (1, LAST):
            y = (v * coefficient) % q
            z = y*y % q
            assert np.all(z*z % q != q-1)
    assert count == 1_900_565
    prob = np.exp(fsum(log_wheel)) / (332_192_866 * log(2))
    tests = ceil(-log(2) / log1p(-prob))
    seconds = (first - 1) * checked_ms()["checked_ms"] / 1000
    print("Heuristic probability per survivor, full list, 14 and median count",
          prob, -expm1(SURVIVORS * log1p(-prob)), -expm1(14 * log1p(-prob)), tests)
    print("Proxy T4 years, affordable seconds/test, ns/step",
          tests*seconds/YEAR, YEAR/tests, 1e9*YEAR/tests/(first-1))


def full_step():
    """One dense step at the largest surviving v. Exclude setup and conversion."""
    from grid_heritage_norm import Fourth

    f = Fourth(S, H, LAST)
    state = g.random_state(2_310)
    x = g.mpz_random(state, f.n)
    y = f.decode(x)
    before = process_time()
    out = f.square(x)
    sparse = process_time() - before
    assert abs(out) < f.n
    before = process_time()
    expected = y*y % f.n
    direct = process_time() - before
    assert f.decode(out) == expected
    print("Quartic bits, sparse, GMP square and remainder, ratio",
          f.n.bit_length(), sparse, direct, direct / sparse)
    del f, x, y, out, expected

    # Different modulus, same platform, Mersenne-specific reduction.
    bits = 332_268_407
    m = (g.mpz(1) << bits) - 1
    y = g.mpz_random(state, m)
    before = process_time()
    z = y*y
    folded = (z & m) + (z >> bits)
    if folded >= m:
        folded -= m
    elapsed = process_time() - before
    assert 0 <= folded < m and (z - folded) % m == 0
    print("Mersenne bits, fold CPU seconds, sparse/fold", bits, elapsed, sparse / elapsed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.prec = 128
    ctx.threads = 1
    parser = ArgumentParser()
    parser.add_argument("--full-step", action="store_true", help="Also time one prize-size square")
    args = parser.parse_args()
    reduced()
    integrated()
    native_screen()
    scale()
    if args.full_step:
        full_step()
