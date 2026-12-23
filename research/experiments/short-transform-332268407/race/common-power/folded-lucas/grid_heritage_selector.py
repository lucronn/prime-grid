"""Exact Bernoulli floor via a dyadic order test, and limits of eliminating the powers."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from math import isqrt, lcm, prod
from pathlib import Path
from statistics import median
from time import process_time

import gmpy2 as g
import numpy as np
from flint import ctx, fmpz, fmpz_poly

from grid_census import YEAR, checked_ms
from grid_heritage_binary import H, L, P, WIDTH
from grid_heritage_crossstep import remaining
from proth_wilson_signal import bernoulli


def targets(c, low, high, both):
    """Possible odd primes with predecessor supported on c and two."""
    labels = []
    for j in range(low+1, high+1):
        value = 1+(c << j)
        if both and (j & (j-1)) == 0:
            value *= 1+(1 << j)
        labels.append(value)
    return labels


def gcd_selector(c, low, labels, compressed):
    """One exact gcd at 3^(c*2^low), with optional reduction by the LCM."""
    modulus = g.mpz(lcm(*labels)) if compressed else None
    x = g.powmod(3, c << low, modulus) if compressed else g.mpz(3)**(c << low)
    a = g.mpz(1)
    f = g.mpz(1)
    for value in labels:
        # Substitute one more layer of roots, keeping all previous values.
        a *= 1+x
        z = f*(1+x)+value*(1-x)
        if compressed:
            # Divide by two in the odd residue ring.
            if g.is_odd(z):
                z += modulus
            f = (z >> 1) % modulus
            a %= modulus
            x = x*x % modulus
        else:
            assert g.is_even(z)
            f = z >> 1
            x = x*x
    if compressed:
        return int(g.gcd(modulus, a, f))
    return int(g.gcd(a, f))


def checkpoint(c, low, labels):
    """Two powers on one common modulus, when the whole band fits the split bound."""
    assert max(labels) < (1 << (2*(low+1)))
    mod = g.mpz(lcm(*labels))
    first = g.powmod(3, c << low, mod)
    last = g.powmod(first, 1 << len(labels), mod)
    return int(g.divexact(g.gcd(last-1, mod), g.gcd(first-1, mod)))


def direct(c, low, high):
    result = 1
    for j in range(low+1, high+1):
        if j % 2:
            continue
        n = 1+(c << j)
        if g.powmod(3, (n-1)//2, n) == n-1:
            result *= n
    return result


def interpolate(values):
    r = len(values)
    x = fmpz_poly([0, 1])
    poly = fmpz_poly([values[-1]])
    tail = fmpz_poly([1])
    for k in range(r-1, 0, -1):
        tail *= 1+x**(1 << k)
        scale, rem = divmod(values[k-1]-values[k], 1 << (r-k))
        assert not rem
        poly += scale*tail
    return (1+x)*tail, poly


def symbolic_tests():
    count = 0
    for c in (7, 13, 37, P):
        for r in range(2, 9):
            low = max(c.bit_length(), r)
            labels = targets(c, low, low+r, False)
            for selective in (False, True):
                values = [n if not selective or i%3 else 1 for i, n in enumerate(labels)]
                a, f = interpolate(values)
                modulus = lcm(*values)
                _, v = interpolate([modulus//n for n in values])
                assert (v*f-modulus) % a == 0
                for k, n in enumerate(values):
                    block = fmpz_poly([1]+[0]*((1 << k)-1)+[1])
                    assert (f-n) % block == 0
                count += 1
    assert count == 56
    print("Symbolic integer eliminations", count)


def controls():
    panels = labels = primes = 0
    for c in (7, 13, 19, 31, 37, 43, 67, P):
        for low in range(max(c.bit_length(), 3), 12):
            for width in range(1, min(low+1, 13-low)+1):
                high = low+width
                if c << high > 200_000:
                    continue
                ordinary = targets(c, low, high, False)
                expected = prod(n for n in ordinary if fmpz(n).is_prime())
                assert expected == direct(c, low, high)
                for both in (False, True):
                    values = targets(c, low, high, both)
                    want = expected
                    if both:
                        want *= prod(1+(1 << j) for j in range(low+1, high+1)
                                     if fmpz(1+(1 << j)).is_prime())
                    assert gcd_selector(c, low, values, False) == want
                    assert gcd_selector(c, low, values, True) == want
                panels += 1
                labels += len(ordinary)
                primes += sum(bool(fmpz(n).is_prime()) for n in ordinary)
    assert (panels, labels, primes) == (198, 571, 124)
    print("GCD panels, positions and prime occurrences", panels, labels, primes)


def compare():
    # The three columns measure only extraction of the prime product.
    for c, low, high, repeats in [(37, 7, 12, 3), (P, 7, 13, 1),
                                  (P, 65, 116, 5), (P, 129, 208, 5),
                                  (P, 257, 324, 3)]:
        labels = targets(c, low, high, False)
        methods = {"direct": lambda: direct(c, low, high),
                   "projected": lambda: gcd_selector(c, low, labels, True)}
        if high <= 13:
            methods["expanded"] = lambda: gcd_selector(c, low, labels, False)
        else:
            methods["endpoints"] = lambda: checkpoint(c, low, labels)
        expected = prod(n for n in labels if fmpz(n).is_prime())
        times = {name: [] for name in methods}
        for i in range(repeats):
            for name in list(methods)[::(-1 if i % 2 else 1)]:
                start = process_time()
                result = methods[name]()
                times[name].append(1000*(process_time()-start))
                assert result == expected
        print("Prime product, coefficient, band, CPU ms", c, low, high,
              {key: round(median(data), 6) for key, data in times.items()})


def calibration(c, k, low):
    """Reconstruct an entire ordinary floor window, including the Fermat candidates."""
    assert fmpz(c).is_prime() and c % 3 == 1 and c < 1 << low
    values = targets(c, low, k, True)
    remaining_product = gcd_selector(c, low, values, True)
    known = [1+(b << j) for j in range(1, low+1) for b in (1, c)
             if fmpz(1+(b << j)).is_prime()]
    recovered = []
    for j in range(low+1, k+1):
        for b in (1, c):
            if b == 1 and j & (j-1):
                continue
            n = 1+(b << j)
            # Every remaining prime exceeds 2^j and n is smaller than 2^(2j).
            if remaining_product % n == 0:
                recovered.append(n)
                remaining_product //= n
    assert remaining_product == 1
    return (sum(pow(n, -1, 1 << k) for n in known+recovered)-1) % (1 << k)


def floor_tests():
    count = 0
    for c in (7, 13, 19, 31, 37, 43, 67, P):
        for k in range(max(5, c.bit_length()+1), 13):
            if c << k > 48_000:
                break
            low = max(c.bit_length(), (k+c.bit_length())//2)
            if low >= k:
                continue
            value = calibration(c, k, low)
            assert int(bernoulli(c << k).floor() % (1 << k)) == value
            count += 1
    start = process_time()
    value = calibration(P, 13, 7)
    assert count == 37 and value == 6847
    print("Floor controls, recorded 13-bit residue, CPU ms", count, value, (process_time()-start)*1000)
    times = {"selector": [], "direct": []}
    for i in range(20):
        for method in list(times)[::(-1 if i % 2 else 1)]:
            start = process_time()
            if method == "selector":
                result = calibration(P, 13, 7)
            else:
                ns = [1+(b << j) for j in range(1, 14) for b in (1, P)]
                result = (sum(pow(n, -1, 8192) for n in ns if fmpz(n).is_prime())-1) % 8192
            times[method].append(1e6*(process_time()-start))
            assert result == value
    print("13-bit window median CPU us", {key: median(t) for key, t in times.items()})


def charges(span):
    """Bound the redundancy in bits for any subset of an exponent interval."""
    # Count short nonzero integer pairs (a,b) up to sign in the hexagon
    # max(|2a|,|7b|,|2a+7b|) <= t, and sum height plus one.
    costs = [0]
    previous = 0
    for t in range(1, isqrt(56*span//3)+2):
        b = t//7
        odd = (b+1)//2 if t % 2 == 0 else b//2
        last = (b*t-7*b*(b+1)//2-odd)//2
        count = t//2+b*(t//2+1)+last
        costs.append(costs[-1]+(t+1)*(count-previous))
        previous = count
        if t < 50:
            brute = [max(abs(2*a), 7*v, abs(2*a+7*v))+1
                     for v in range(b+1) for a in range(-t//2, t//2+1)
                     if (v or a > 0) and max(abs(2*a), 7*v, abs(2*a+7*v)) <= t]
            assert len(brute) == count and sum(brute) == costs[t]
    total = 0
    layer = 1
    while layer <= span:
        d = span//layer
        end = span//d
        height = isqrt(56*d//3)+1
        assert 3*height**2 > 56*d
        total += (end-layer+1)*costs[height]
        layer = end+1
    return total


def check_layers():
    """Check actual products, LCMs and the order bound on smaller grids."""
    rng = np.random.default_rng(127)
    for span in (8, 16, 32, 64, 128, 256):
        for stride in (1, 2, 5):
            indices = np.flatnonzero(rng.integers(0, stride, span+1) == 0)
            labels = [(P << (10+2*int(i)))+1 for i in indices]
            redundancy = prod(labels)//lcm(*labels)
            assert redundancy.bit_length()-1 <= charges(span)
    print("Reduced LCM checks", 18)


def prices():
    live = remaining()
    # N_j > 2^(j+6), and log2(N_j) < j+7.
    total = tests = steps = 0
    for start in range(0, len(live), 1 << 20):
        ids = np.flatnonzero(live[start:start+(1 << 20)])+start
        j = L+1+2*ids
        total += int((j+6).sum())
        # Keep the same final exponent as the earlier modeled 50% prefix.
        prefix = j[j <= 420_552_290]
        tests += len(prefix)
        steps += int((prefix+5).sum())
    print("Old prefix after eight strikes, tests, updates, projected T4 years", tests, steps,
          steps*checked_ms()["checked_ms"]/1000/YEAR)
    assert (tests, steps) == (9_076_204, 3_415_998_725_731_610)
    redundant = charges(WIDTH//2-1)
    assert (total, redundant) == (5_505_310_658_582_206, 8_279_690_282_301)
    print("Sum lower bound, redundant bits upper bound, saving percent", total, redundant,
          100*redundant/total)
    print("Whole grid, LCM minimum TB, dense write years",
          (total-redundant)/8e12, (total-redundant)*(L+1)/(8*320e9*365*86400))


def exact_digits(k):
    """Prove a block of the actual target floor using only the initial labels."""
    assert 32 <= k <= 65536
    known = [3]
    primorial = g.primorial(65_536)
    tests = 0
    start = process_time()
    for j in range(2, k):
        for c in (1, P):
            if c == 1 and j & (j-1):
                continue
            if c == P and j%2:
                continue
            n = g.mpz(1)+(g.mpz(c) << j)
            if n <= 65536:
                prime = bool(fmpz(int(n)).is_prime())
            elif g.gcd(n, primorial) > 1:
                continue
            else:
                assert c < 1 << j and n % 12 == 5
                prime = g.powmod(3, (n-1)//2, n) == n-1
                tests += 1
                if prime:
                    assert pow(3, int(n-1)//2, int(n)) == n-1
            if prime:
                known.append(int(n))
    residue = (sum(pow(n, -1, 1 << k) for n in known)-1) % (1 << k)
    # All later terms are one modulo 2^k. Three periodic exclusions on
    # the Proth side and a separate allowance for all Fermat positions.
    qs = (11, 13, 41)
    assert all(pow(2, 60, q) == 1 for q in qs)
    slots = sum(all(P*pow(2, j, q) % q != q-1 for q in qs) for j in range(0, 60, 2))
    assert slots == 18
    unknown = slots*((H+59)//60)+H.bit_length()
    upper = residue+unknown
    drop = (residue ^ upper).bit_length()
    assert drop < k and residue >> drop == upper >> drop
    block = residue >> drop
    digest = sha256(block.to_bytes((k-drop+7)//8, "little")).hexdigest()
    if k == 4096:
        assert len(known) == 20 and tests == 453 and drop == 28
        assert digest == "bb354f201e613dbeb46bd5cd34eeee9627eeed864a66833e6390bb06595680ca"
        assert block.to_bytes(509, "little") == Path(__file__).with_suffix(".bits").read_bytes()
        a = sum(Fraction(1, p) for p in known)-1
        assert a.numerator*pow(a.denominator, -1, 1 << k) % (1 << k) == residue
        print("Certified positions by coefficient",
              [(c, j) for c in (1, P) for j in range(1, k) if 1+(c << j) in known])
        print("Low word of constant, remaining count bound", residue % (1 << 32), unknown)
    print("Ordinary floor, known primes, Proth tests, CPU s", len(known), tests, process_time()-start)
    print("Starting bit, end exclusive, bit count, digest", drop, k, k-drop, digest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--digits", action="store_true", help="also check the first 4096 positions")
    parser.add_argument("--grid", action="store_true", help="price all remaining positions")
    args = parser.parse_args()
    ctx.threads = 1
    ctx.prec = 160
    symbolic_tests()
    controls()
    compare()
    floor_tests()
    check_layers()
    if args.grid:
        prices()
    if args.digits:
        exact_digits(4096)
