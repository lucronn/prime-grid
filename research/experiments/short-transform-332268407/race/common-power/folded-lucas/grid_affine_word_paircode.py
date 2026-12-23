"""One common Proth power and a short address for either one or two prime hits."""
from collections import Counter
from ctypes import CDLL, c_int, c_uint, c_uint64, c_void_p
from hashlib import sha256
from itertools import combinations
from math import ceil, exp, gcd, lcm, log, log1p, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import gcd as mp_gcd, mpz, powmod

from grid_affine_word_shifts import RATE, YEAR
from grid_affine_word_twist_density import progression
from grid_strip_holdout import small_primes


P = 33_554_467
SEED = 123_456_794
BITS = 24
D = 1 << 17
K = 1453
DEPTH = 36


def make_pairs(p, seed, bits, low, span):
    """Realize b/a = (1+p*seed)^(2^i) mod p^3 in a narrow interval."""
    choices = []
    for i in range(bits):
        delta = (pow(1+p*seed, 1 << i, p**3)-1)//p
        inverse = pow(delta, -1, p*p)
        for t in range(2, span//p+1, 2):
            a = low + (t*inverse-low) % (p*p)
            b = a+p*t
            if b < low+span and gcd(a*b, 6*p) == 1:
                assert (b-a*pow(1+p*seed, 1 << i, p**3)) % p**3 == 0
                choices.append((a, b))
                break
        else:
            raise ValueError(f"No pair at bit {i}")
    return choices


def multiplier(pairs, index):
    return prod(pair[(index >> i) & 1] for i, pair in enumerate(pairs))


def common(pairs):
    return prod(lcm(a, b) for a, b in pairs)


class Locator:
    def __init__(self, p, seed, pairs, degree, k):
        self.p = p
        self.size = 1 << len(pairs)
        assert fmpz(p).is_prime() and 2*self.size < p
        self.base = pow(multiplier(pairs, 0) << k, degree, p**3)
        self.ratio = pow(1+p*seed, degree, p**3)
        c = self.base+1
        t = (self.ratio-1)//p
        if gcd(self.base*c*t, p) != 1:
            raise ValueError("The center and slope must be units")
        self.lows = tuple(pow(c, h, p) for h in range(3))
        self.by_third = {3*low//p: h for h, low in enumerate(self.lows)}
        if len(self.by_third) != 3:
            raise ValueError("The three hit counts need distinct thirds")
        if any(pow(c, (p-1)//int(q), p) == 1 for q, _ in fmpz(p-1).factor()):
            raise ValueError("The residue order must exceed the population")
        self.linear = pow(self.base*t*pow(c, -1, p), -1, p)
        self.cross = pow(-self.base*t*t, -1, p)

    def label(self, index):
        return (1+self.base*pow(self.ratio, index, self.p**3)) % self.p**3

    def project(self, value):
        """Keep two digits and a third-bin tag. Reserve one word for overflow."""
        p = self.p
        if value % p not in self.lows:
            return 3*p*p
        return 3*int(value % (p**3))//p

    def decode(self, word):
        """Decode zero, one or two hits. An overflow returns None for subdivision."""
        p = self.p
        high, third = divmod(word, 3)
        count = self.by_third[third]
        if high >= p*p or high < 0:
            return None
        c = self.base+1
        value = high*p+pow(c, count, p)
        if count == 0:
            return () if value == 1 else None
        scaled = value*pow(c, -count, p*p) % (p*p)
        total = ((scaled-1)//p * self.linear) % p
        if count == 1:
            return (total,) if total < self.size and self.label(total) == value else None
        # N_i N_j - N_0 N_(i+j) = -A (R^i-1)(R^j-1).
        difference = (value-c*self.label(total)) % (p**3)
        if difference % (p*p):
            return None
        product = (difference//(p*p) * self.cross) % p
        disc = (total*total-4*product) % p
        if not disc or pow(disc, (p-1)//2, p) != 1:
            return None
        root = int(fmpz(disc).sqrtmod(p))
        pair = tuple(sorted(((total+sign*root)*((p+1)//2)) % p for sign in (-1, 1)))
        if pair[-1] >= self.size or sum(pair) != total:
            return None
        if prod(self.label(i) for i in pair) % (p**3) != value:
            return None
        return pair


def locate(subset, read):
    """Use one child per split, keeping a known overflowing node implicitly."""
    hits = read(subset)
    while hits is None:
        middle = len(subset)//2
        assert middle
        hits = read(subset[:middle])
        if hits == ():
            subset = subset[middle:]
            hits = None
        else:
            subset = subset[:middle]
    return hits


def production(pairs):
    low, high = map(prod, zip(*pairs))
    assert high < 1 << K
    lengths = []
    for u in (low, high, common(pairs)):
        power = D * arb(u << K).log()
        row = []
        for base in (2, 10):
            units = power / arb(base).log()
            length = int(units.floor().unique_fmpz())+1
            assert units+arb(2)**-100 < length
            row.append(length)
        lengths.append(row)
    print("Binary and decimal lengths of extremes and twice shared exponent", lengths)
    assert lengths[0][1] >= 100_000_000
    locator = Locator(P, SEED, pairs, D, K)
    print("Low digits, output bits", locator.lows, (3*P*P).bit_length())
    rng = Random(2310)
    last = (1 << BITS)-1
    probes = [(), (0,), (last,), (0, last), (last-1, last)]
    probes.extend((1 << i,) for i in range(BITS))
    probes.extend(tuple(sorted(rng.sample(range(last+1), 2))) for _ in range(2048))
    for expected in probes:
        value = 1
        for index in expected:
            actual = (1+pow(multiplier(pairs, index) << K, D, P**3)) % (P**3)
            assert actual == locator.label(index)
            value *= actual
        assert locator.decode(locator.project(value)) == expected
    print("Full-parameter synthetic reads", len(probes))
    for planted in [(0, 1, 2), (last-2, last-1, last), tuple(rng.sample(range(last+1), 128))]:
        reads = []

        def read(subset):
            reads.append(len(subset))
            value = prod(locator.label(i) for i in planted if i in subset)
            return locator.decode(locator.project(value))

        result = locate(range(last+1), read)
        assert result and set(result) <= set(planted) and len(reads) <= BITS
        print("Planted hits, reads to locate a hit", len(planted), len(reads))
    return lengths


def divisors(pairs, primes):
    multiple = common(pairs)
    assert all(multiple % q for q in primes)
    choices = np.array(pairs, dtype=np.uint64)
    assert choices.shape == (24, 2) and BITS == 24
    trials = np.array(primes, dtype=np.uint64)
    first = np.zeros(1 << BITS, dtype=np.uint16)
    with TemporaryDirectory() as temp:
        path = Path(temp)/"paircode.so"
        run(["rtk", "proxy", "clang++", "-std=c++17", "-O3", "-fPIC", "-shared",
             "-Wall", "-Wextra", "-Werror", str(Path(__file__).with_suffix(".cpp")),
             "-o", str(path)], check=True)
        lib = CDLL(str(path))
        for function in (lib.strike, lib.verify):
            function.argtypes = [c_void_p, c_uint, c_uint64, c_void_p, c_uint, c_void_p]
            function.restype = c_int
            start = process_time()
            result = function(choices.ctypes.data, K, D, trials.ctypes.data, len(primes),
                              first.ctypes.data)
            assert result == 0
            print(function.__name__, "CPU seconds", process_time()-start)
    for index in (0, 1, 2, 3, 2310, 123456, (1 << BITS)-1):
        base = multiplier(pairs, index) << K
        hit = next((i for i, q in enumerate(primes, 1) if pow(base, D, q) == q-1), 0)
        assert first[index] == hit
    return first


def screen(pairs):
    trial = list(small_primes(1 << (DEPTH//2)))
    primes = progression(2*D, 1, DEPTH, trial)
    assert primes == [q for q in range(2*D+1, 1 << DEPTH, 2*D) if fmpz(q).is_prime()]
    first = divisors(pairs, primes)
    trials = np.array(primes, dtype=np.uint64)
    live = first == 0
    assert sha256(live).hexdigest() == "d10a4741312f5dac970cb6a3d87303895e9b7c5d9e371b93db0012e5e2a415af"
    print("First trial and final survival digest", primes[0], sha256(live).hexdigest())
    for bits in (24, 28, 32, 34, DEPTH):
        n = int(np.searchsorted(trials, 1 << bits))
        keep = int(live.sum()) + int(np.count_nonzero(first > n))
        expected = (1 << BITS)*prod(1-D/(q-1) for q in primes[:n])
        print("Depth, trial count, actual vs uniform prediction", bits, n, keep, expected)
    return live


def price(count, lengths, depth=DEPTH):
    annual_bytes = RATE*YEAR
    low, high, common_length = [row[0] for row in lengths]
    for width in (low, high):
        chance = exp(np.euler_gamma)*depth/width
        log_miss = log1p(-chance)
        odds = chance/(1-chance)
        zero = exp(count*log_miss)
        one = zero*count*odds
        two = one*(count-1)*odds/2
        print("Width, modeled mean, P(0), P(1), P(2), P(1 or 2), 50% rank",
              width, count*chance, zero, one, two, one+two, ceil(-log(2)/log_miss))
    product_bits = count*(low-1)
    squares = common_length-2
    print("Full product minimum TB, one-write device-years",
          product_bits/8e12, product_bits*squares/(8*annual_bytes))
    minimum_tests = ceil(-log(2)/log1p(-exp(np.euler_gamma)*depth/low))
    per_input = (low-1)*squares/(8*annual_bytes)
    print("50% minimum product write years, maximum isolated labels in one year",
          minimum_tests*per_input, int(1/per_input))


def reduced():
    """Calculate the actual prime-product gcd and compare all decisions with FLINT."""
    p, seed = 41, 2
    pairs = make_pairs(p, seed, 4, 1, 10*p*p)
    indices = range(1 << len(pairs))
    values = [multiplier(pairs, i) for i in indices]
    start = max(values).bit_length()
    histogram = Counter()
    shared_time = separate_time = 0.
    projected_misses = reads = probes = 0
    for degree in (2, 4):
        for k in range(start, start+120):
            try:
                locator = Locator(p, seed, pairs, degree, k)
            except ValueError:
                continue
            numbers = [mpz(1)+(mpz(v) << k)**degree for v in values]
            known = tuple(i for i, n in enumerate(numbers) if fmpz(int(n)).is_prime())
            histogram[len(known)] += 1
            exponent = (mpz(common(pairs)) << k)**degree//2
            assert all(exponent % (n//2) == 0 and (exponent//(n//2)) % 2 for n in numbers)
            before = process_time()
            separate = tuple(i for i, n in enumerate(numbers) if powmod(3, n//2, n) == n-1)
            separate_time += process_time()-before
            assert separate == known

            def read(subset):
                nonlocal shared_time, reads, projected_misses
                before = process_time()
                modulus = prod(numbers[i] for i in subset)
                value = int(mp_gcd(modulus, powmod(3, exponent, modulus)+1))
                result = locator.decode(locator.project(value))
                if subset == indices:
                    shared_time += process_time()-before
                    # Negative control. Projecting the two inputs before their gcd.
                    shortcut = int(mp_gcd(modulus % (p**3), (powmod(3, exponent, p**3)+1) % (p**3)))
                    projected_misses += locator.project(shortcut) != locator.project(value)
                reads += 1
                expected = tuple(i for i in known if i in subset)
                assert value == prod(numbers[i] for i in expected)
                assert result == (expected if len(expected) <= 2 else None)
                return result

            found = locate(indices, read)
            assert bool(found) == bool(known) and set(found) <= set(known)
            for count in range(3):
                for subset in combinations(indices, count):
                    word = locator.project(prod(numbers[i] for i in subset))
                    assert locator.decode(word) == subset
                    probes += 1
    assert histogram == {0: 26, 1: 7, 2: 2, 3: 1}
    print("Reduced batch hits, gcd reads, synthetic checks", histogram, reads, probes)
    print("Incorrect words from projecting first", projected_misses)
    print("Shared first reads and separate tests in CPU seconds", shared_time, separate_time)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay")
    ctx.threads = 1
    ctx.prec = 192
    started = process_time()
    pairs = make_pairs(P, SEED, BITS, 1 << 45, 1 << 41)
    lengths = production(pairs)
    reduced()
    live = screen(pairs)
    price(int(live.sum()), lengths)
    print("Replay CPU seconds", round(process_time()-started, 3))
