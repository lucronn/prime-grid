"""Finite CRT cuts for the exact signed norm address and its early mask."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod

from prime_norm_window_guarded_rows import prime


def parameters():
    # Lee (39), inherited cyclotomic bound at q=8. The interval has
    # endpoints 2^j and 2^(j+1), with 17 < log x < 26 throughout.
    for j in (25, 36):
        log_upper = 19 if j == 25 else 26
        error = (F(log_upper, 24) + F(1, 12) + F(6, 17)
                 + (F(1, 6) + F(3, 17))*3)
        root = 2**((j+2)//2)
        count = 2**j // (4*log_upper) - 2*root*error
        assert count > 300_000
        print("inert band", j, "strictly more than", int(count))

    # Row shift bits plus the modulus bits charged on diagonal lifts.
    for ranks, additive, bare in ((239674, 10000, 2048), (262144, 2048, 384)):
        for kind, length, bits, digit_size in (
            ("translation", ranks, additive, 26),
            ("square", ranks, bare, 26),
            ("promised", ranks, 300, 37),
            ("fixed list", 115372 if ranks == 239674 else 116072, 12000, 26),
        ):
            general = 26*(length-1)
            if kind == "translation":
                low, extra = 0, general+52*bits
            else:
                extra = 4*bits*digit_size
                low = general+2*extra
            assert length-1+2*bits < 300_000
            assert 2*general < 173058804
            # Leave a factor four for the half interval and endpoint
            # rounding, and an optional extra early prime for a pair.
            margin = 173058884-166096404-low-extra-2
            if kind == "promised":
                margin -= 36
            assert margin > 13000
            print(ranks, kind, bits, "low", low, "extra", extra, "margin", margin)

    # S > .69 by the early-mask Mertens formula, so -log S < .38
    # (lower-bound exp(.38) by its first four terms).
    s = F(25, 36)*(1-F(1, 2*17**2))/(1+F(1, 2*17**2))
    x = F(38, 100)
    assert s > F(69, 100) and s*(1+x+x*x/2+x**3/6) > 1
    assert (1+F(1, 2**25))*x + F(2**36, 2**118) < F(39, 100)
    assert 8*320*10**9*31557600 < 2**67


def crt(pairs):
    value, step = 0, 1
    for modulus, residue in pairs:
        value += step*((residue-value)*pow(step, -1, modulus) % modulus)
        step *= modulus
    return value, step


def digits(index, width):
    return tuple(bit for j in range(width) for bit in
                 ((index >> j) & 1, 1-((index >> j) & 1)))


def label(v):
    return 17+72*v


def prime_column(start, step, good):
    for j in range(1024):
        z = start+j*step
        if good(z):
            return z
    raise AssertionError("miniature prime search exhausted")


def hits(v, w, size, bound):
    sieve = [p for p in range(5, bound+1) if prime(p)]
    return [i for i in range(size) if all(label(v+i*w) % p for p in sieve)]


def translation():
    strike = (7, 23)
    code = (5, 11, 13, 17)
    width = len(code)//2
    rows = range(2**width)
    shifts = []
    for a in rows:
        pairs = [(p, 0) for p in strike] + list(zip(code, digits(a, width)))
        shifts.append(crt(pairs)[0])
    zeros = 0
    for b in rows:
        pairs = [(p, -17*pow(72, -1, p)-i) for i, p in enumerate(strike, 1)]
        pairs += [(p, 1-bit-17*pow(72, -1, p))
                  for p, bit in zip(code, digits(b, width))]
        start, step = crt(pairs)
        z = prime_column(start, step, lambda z: prime(label(shifts[b]+z)))
        for a in rows:
            live = hits(shifts[a]+z, 1, 3, 23)
            assert live == ([0] if a == b else [])
            zeros += not live
            # Select two of four padded positions. The diagonal is
            # retained precisely for subsets containing the first.
            for picked in combinations(range(4), 2):
                selected = [live[j] for j in picked if j < len(live)]
                assert bool(selected) == (a == b and 0 in picked)
    missing_reverse = sum(not any(x == 0 and y == 1 for x, y in zip(
        digits(a, width)[::2], digits(b, width)[::2]))
        for a in rows for b in rows if a != b)
    assert missing_reverse
    print("translation", len(shifts), "diagonals", zeros, "zero crosses",
          "one direction misses", missing_reverse)


def binary(code, strikes, promise):
    moduli = [p*p for p in code]
    m = prod(strikes.values())
    width = len(code)//2
    rows = range(2**width)
    h = [crt(zip(moduli, digits(a, width)))[0] for a in rows]
    radix = 1 << (m*prod(moduli)**2).bit_length()
    low = [m*x*x for x in h]
    assert len(set(low)) == len(rows) and max(low) < radix
    seen = []
    for b in rows:
        start, step = crt((p*p, (72*m*(p+1-bit)-17)*pow(72*radix, -1, p*p))
                          for p, bit in zip(code, digits(b, width)))

        def good(z):
            if not prime(label(low[b]+radix*z)):
                return False
            return not promise or all(gcd(label(x+radix*z), 5*7) == 1 for x in low)

        z = prime_column(start, step, good)
        base = label(radix*z)
        w, _ = crt([(2, 1)] + [(p*p, (72*m-base)*pow(72*i, -1, p*p))
                              for i, p in strikes.items()])
        for a in rows:
            v = low[a]+radix*z
            assert v % radix == low[a] and v // radix == z
            for i, p in strikes.items():
                n = label(v+i*w)
                assert (n-72*m*(h[a]**2+1)) % (p*p) == 0
                assert n % p == 0 and n % (p*p) and p % 8 == 7
            n = label(v)
            if a != b:
                assert any(n % p == 0 and n % (p*p) and p % 8 in (5, 7)
                           for p in code)
            assert prime(n) == (a == b)
            live = hits(v, w, max(strikes)+1, 7 if promise else 23)
            if promise:
                assert live == [0]
            else:
                assert (0 in live) == (a == b)
            seen.append(int(prime(n)))
    assert seen == [int(a == b) for b in rows for a in rows]
    print("binary", "promised" if promise else "bare", "entries", seen)


def miniature_counts():
    for first in (0, 1024):
        examples = Counter()
        for v in range(first, first+256):
            n = label(v)
            c = sum(isqrt(n-2*y*y)**2 == n-2*y*y for y in range(1, isqrt(n//2)+1))
            word = 948819*prod(c-r for r in (0, 2, 4, 8, 16, 32)) % 2**20
            if all(n % j for j in range(2, isqrt(n)+1)):
                assert c == word == 1
                examples["prime"] += 1
            for p in (5, 7, 13, 23, 29):
                if n % p == 0 and n % (p*p):
                    assert c == word == 0
                    examples["inert"] += 1
                if n % (p*p) == 0 and c:
                    examples["second power"] += 1
            if n % 17 == 0 and n % (17**2) and c:
                examples["split"] += 1
        assert all(examples[key] for key in ("prime", "inert", "second power", "split"))
        print("direct counts", first, dict(examples))
    for p in (7, 23, 31):
        assert all((1+x*x) % p for x in range(p))
        assert any((1+x) % p == 0 for x in range(p))
    assert any((1+x*x) % 5 == 0 for x in range(5))


if __name__ == "__main__":
    parameters()
    translation()
    binary((5, 13), {1: 7, 3: 23}, False)
    binary((13, 29), {1: 7}, True)
    miniature_counts()
